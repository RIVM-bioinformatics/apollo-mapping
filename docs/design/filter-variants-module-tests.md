# Design: isolated Snakemake module integration tests

## Goal

Run pytest integration tests such as `tests/workflow/modules/test_module_filter_variants.py`
against real rules from a selected module and frozen upstream artifacts. Keep
Apollo's command-line options and validation, without running earlier
CPU-intensive pipeline stages or changing juno-library.

The harness should also be reusable for other modules with different input
and output file types. A module may require several input types, not just one.

## Assessment of the subclass approach

A test-only subclass of `ApolloMapping` is a good starting point. Its inherited
`_parse_args()` already calls Juno's parser and Apollo's argument processing,
and a separate `run_module()` can invoke Snakemake without calling
`Pipeline.run()`. No changes to juno-library are needed.

There are important boundaries:

- `_parse_args()` is not equivalent to `setup()`. Apollo loads
  `tool_parameters.yaml` and `pipeline_parameters.yaml` and builds
  `user_parameters` in `ApolloMapping.setup()` **after** the Juno setup
  performs sample discovery. Calling `_parse_args()` alone does not produce
  the complete production configuration.
- Parsing is not propagation. Hierarchical options are stored by the
  `SnakemakeParser` action under `args.workflowparams`, but the current Apollo
  code does not merge that tree into the filter configuration. The parser
  context names and option names also differ from the keys read by
  `get_filter_thresholds`. The test must not invent a separate mapping and
  then claim it verified the production CLI path.
- `Pipeline` already supports `input_type="vcf"`, `"bam"`, and
  `"bam_and_vcf"`, but its discovery/validation methods are private and its
  filename-based discovery does not model the VCF, fit and prior YAMLs, BED
  and checkpoint together. Subclassing cannot simply override those private
  methods. Use an explicit module-input adapter instead of relying on
  name-mangled methods or dummy FASTQs.
- `_parse_args()` is a protected method and still performs Apollo reference
  and option validation; parser construction also reads reference metadata.
  Supply a valid isolated reference dataset or other valid production inputs.
  Do not silently skip validation or claim this removes all external
  prerequisites. Compatibility with the installed juno-library version must
  be verified.
- `filter_variants.smk` is not a self-contained Snakemake `module`: it
  accesses globals, named upstream rule outputs, and a checkpoint. Merely
  including it in a temporary Snakefile is insufficient.

## Proposed design

### 1. Shared runner, pipeline adapter, and module blueprints

Separate the generic module-run lifecycle from the pipeline-specific CLI and
the module-specific fixtures. Replace the current `SnakemakeModuleRunner` in
`tests/modulerunner.py` with the following class hierarchy:

```text
Pipeline                              ApolloMapping
   ^                                       ^
   |                                       |
SnakemakeModuleRunner (abstract)           |
   ^                                       |
   +--------- ApolloModuleRunner -----------+
                    ^
                    |
        +-----------+---------------------+
        |                                 |
FilterVariantsModuleRunner    IdentifySpeciesModuleRunner
```

In Python this uses `class ApolloModuleRunner(SnakemakeModuleRunner,
ApolloMapping)`. Its method resolution order is
`ApolloModuleRunner -> SnakemakeModuleRunner -> ApolloMapping -> Pipeline`.
The shared runner supplies `run_module()`; Apollo supplies its argument
registration and `_parse_args()`. Do not override `_parse_args()` or the
dataclass constructor in the generic runner. Verify this MRO and constructor
behavior against the installed versions before relying on it; if it proves
incompatible, retain the same interfaces and use composition instead of
patching Juno internals.

The abstract `SnakemakeModuleRunner(Pipeline)` is a reusable blueprint. It
orchestrates parsing once, obtaining pipeline configuration, preparing the
module's files, and invoking Snakemake. It owns no Apollo option names, sample
naming assumptions, module paths or biological assertions. It must not call
`Pipeline.setup()` or `Pipeline.run()`.

The abstract `ApolloModuleRunner` implements the pipeline-specific
configuration hook using Apollo's shared production configuration method.
Each concrete module runner provides the test Snakefile and an input
preparation/target hook; neither duplicates parsing or invocation.
Module-specific pytest classes contain the actual parameter cases and output
assertions. These pytest classes are not runner subclasses: pytest test
classes must remain constructible without runner constructor arguments.

#### Interfaces and example usage

Illustrative blueprint, not implementation code:

```python
class SnakemakeModuleRunner(Pipeline, ABC):
    @abstractmethod
    def prepare_workflow_config(self, args: argparse.Namespace) -> WorkflowConfig:
        """Return production-equivalent config and configfile overrides."""

    @abstractmethod
    def prepare_module(self, workdir: Path, case: ModuleCase) -> ModuleInputs:
        """Stage this module's inputs and return its Snakefile and targets."""

    def run_module(self, workdir: Path, case: ModuleCase) -> ModuleRun:
        """Parse, prepare, run Snakemake, and return output/config locations."""


class ApolloModuleRunner(SnakemakeModuleRunner, ApolloMapping):
    def prepare_workflow_config(self, args: argparse.Namespace) -> WorkflowConfig:
        return self.prepare_apollo_workflow_config(args)


class FilterVariantsModuleRunner(ApolloModuleRunner):
    def prepare_module(self, workdir: Path, case: ModuleCase) -> ModuleInputs:
        # Stage normalized VCF, fitted tables, priors, checkpoint data and blacklist.
        # Return the filter test Snakefile and concrete VCF target(s).
        ...


class IdentifySpeciesModuleRunner(ApolloModuleRunner):
    def prepare_module(self, workdir: Path, case: ModuleCase) -> ModuleInputs:
        # Stage paired FASTQs and reference/index data for the selected case.
        # Return the species test Snakefile and concrete reference target(s).
        ...
```

`WorkflowConfig` contains Snakemake `config` and the user-parameter overrides
normally provided as a config file. `ModuleCase` holds the CLI argument vector
and module-specific fixture selection. `ModuleInputs` identifies the test
Snakefile, sample metadata/sheet when required, and concrete targets.
`ModuleRun` exposes effective configuration, output paths and captured
diagnostics for assertions. Use small typed data structures; their final
shape can be reduced if an existing repository type fits.

For example, `tests/workflow/modules/test_module_filter_variants.py` instantiates a fresh
`FilterVariantsModuleRunner` per parametrized pytest case and calls
`run_module(tmp_path, case)`. A separate
`tests/workflow/modules/test_module_identify_species.py` can do the same with
`IdentifySpeciesModuleRunner`. Each module's test file supplies its own cases,
expected outputs and assertions. The second runner is an example of the
extension point, not a requirement to implement species tests in the first
increment.

#### Shared `run_module` lifecycle

1. Construct the runner with a fresh parser and `sample_sheet` /
   `user_parameters_file` paths inside `tmp_path`. Set its `argv` to the
   case's real Apollo CLI arguments plus temporary input/output/work paths,
   then call `self._parse_args()` **once**.
2. Call `prepare_workflow_config(args)`, and `prepare_module(workdir, case)`;
   create an isolated sample sheet if the selected workflow needs one.
3. Invoke Snakemake directly on the returned test Snakefile with explicit
   targets, effective configuration and its user-parameter overrides, local
   execution and bounded resources. Preserve the normal config/configfile
   precedence.
4. On failure, surface the exception or unsuccessful return and diagnostics;
   on success return `ModuleRun` for module-specific assertions.

Use a new instance and work directory for every case; no shared mutable parser
or output state. Fixture staging must not mutate committed source files. The
runner does not redefine `input_type`: input preparation belongs to each
module, not Juno's private discovery methods. It does not fabricate FASTQs,
or run the audit/report lifecycle. Snakemake Conda environments default to the
checkout's `.snakemake/conda` cache so they can be reused across test runs;
module outputs and other Snakemake state remain in the isolated work directory.
An explicit case prefix or parsed CLI `--prefix` can select another cache.

### 2. Share configuration, without refactoring juno-library

Extract the Apollo-specific configuration assembly from `ApolloMapping.setup()`
into a small shared Apollo helper or method, then call it from both normal
setup and `ApolloModuleRunner`. This is a limited change in Apollo, not a
refactor of juno-library. Preserve the existing normal-run precedence and
string/boolean conventions unless explicitly correcting a documented bug.

Add a production CLI-to-config mapping for the hierarchical options that the
module actually consumes, shared by both callers. Explicitly translate
`args.workflowparams["filter_variants"]["filter_variants_species" or
"filter_variants_strain"]` to the corresponding existing Snakemake config
sections/keys. Include per-reference omit options. Keep CLI values typed,
including `None` for `NA`, and ensure defaults survive partial overrides.

This mapping is necessary for CLI-to-output integration tests: at present,
calling `_parse_args()` alone cannot establish that the real workflow uses
those arguments. Compare the effective `config` plus user-parameter overrides
for equivalent normal and module-test setups; do not treat argparse acceptance
as evidence that a flag changes the workflow.

Other Apollo CLI options remain accepted and retain their existing validations.
This design does not promise to repair propagation for unrelated options.
Tests may use any option combination that passes production validation.

### 3. Module-specific input preparation and test workflows

Each concrete runner implements `prepare_module` using an explicit case
description rather than inferring sample names from arbitrary filenames.
Map the necessary sample IDs and named artifact roles to fixture files and
their expected paths. Validate required files and duplicates, copy inputs into
an isolated `tmp_path`, and provide a sample sheet where required. Extract
shared staging helpers only for genuinely common operations; do not require a
separate adapter class for every module.

The test
Snakefile defines the workflow-specific upstream rule/checkpoint output
contracts that are needed to load the real module. It must not duplicate
filtering logic. Fixture-backed checkpoint behavior must let
`checkpoints.assign_reference.get(...)` resolve against a staged checkpoint output
without running the checkpoint.

For the first module, prefer a checked-in test Snakefile under
`tests/workflow/modules/` over a generated one. A temporary Snakefile is feasible,
but Snakemake needs an actual readable file, not just an in-memory string, and
relative `include`, `script`, and `conda` paths must remain resolved relative
to the production module's file. Generate a temporary wrapper only if it
materially reduces duplication for multiple modules; no production Snakefile
test hook is needed.

The filter tests start from the normalized VCF and frozen fit and prior YAMLs.
Only filtering, simplification and final selection execute; coverage-track and
curve-fitting rules are excluded even though they are declared in the module.

For example, `identify_species.smk` needs `SAMPLES` entries for paired FASTQs,
`OUT`, `PATH_TO_REFERENCES`, `CONDITIONAL_TARGETS`,
`MultiReferenceProvider.EXTERIOR_FASTA`, and configuration-dependent reference
values. It also checks for the `apollo-match-reference` executable while
loading. Its test workflow must provide that context and its concrete cases
must choose targets/configuration for the branch being tested; the generic
runner cannot assume the filter module's VCF/YAML contract applies.

### 4. Filter module fixtures and expected behavior

Stage a normalized VCF, fitted and prior coverage and quality PPF YAMLs,
reference-assignment checkpoint data, and blacklist BED. Include valid
sample/reference IDs and expected output paths. The main target is
`variants/filtered/<sample>_on_<ref_type>-passed.vcf` under `output_dir`.

The user confirmed that `NA` disables only the specified lower or upper
threshold bound. `get_filter_thresholds` preserves `None` for a disabled
bound, and the script omits that comparison rather than substituting a
threshold. Per-reference omit parameters control the corresponding filters.

For each integration case, assert expected records and `FILTER` labels in the
**labeled** VCF, and expected retained SNPs in the **passed** VCF. The latter
contains only passing records and cannot establish the labels of filtered
records. Design input records and frozen priors so expectations are explicit
and deterministic.

## Responsibilities

- **`ApolloMapping`:** owns production parsing, validation, defaults, and the
  shared CLI-to-Snakemake configuration mapping.
- **`SnakemakeModuleRunner`:** reusable abstract pipeline runner that
  orchestrates parsing, staging and Snakemake invocation.
- **`ApolloModuleRunner`:** combines the shared runner with Apollo's parser and
  provides the Apollo configuration hook.
- **Per-module runners:** validate and stage their own inputs, and specify the
  test workflow and targets. Shared filesystem helpers remain module-agnostic.
- **Per-module pytest classes:** define cases and assert biological results.
- **Test Snakefile:** supplies the module's required workflow context and
  upstream symbol contracts and includes the production rules.
- **Production module and script:** perform the actual filtering under test.

Snakemake's declarative workflow is the appropriate functional component;
classes are used only for the cohesive pipeline and adapter responsibilities.

## Integration and end-to-end verification

Add or update focused pytest integration cases for:

- An actual species and strain run with distinct CLI threshold overrides,
  verifying both effective config and changed VCF records.
- Fitted thresholds and no-fit prior fallback; boundary values; each disabled
  lower/upper bound via `NA`; and per-reference quality/coverage omission.
- Species multiclade blacklist behavior with overlapping and non-overlapping
  records.
- Missing required fixture failure and a dry-run assertion that only filtering
  and selection jobs are scheduled.
- Isolated work directories and repeated/parallel cases without shared config
  or global-state contamination.
- The same shared runner lifecycle works with both a filter module case and,
  when that follow-up is implemented, an identify-species module case, without
  duplicating parsing or Snakemake invocation.
- Equivalent CLI values/defaults in the normal and module-test configuration
  paths, including partial overrides and configuration precedence.

Run actual filtering tools with the module's declared environment, not mocked
executables. Test both fitted and no-fit cases using frozen fitting outputs.

Retain the existing full-pipeline CLI DAG dry runs in
`tests/test_dag_dryrun.py` as end-to-end regression checks for options that
modify the DAG. Verify filter options through the isolated integration tests,
which are not substitutes for a complete pipeline end-to-end run.

Run the focused module tests and DAG dry-run tests using the repository's
configured test environment. Snakemake, the required workflow tools and their
environments, plus a valid Apollo reference dataset for argument validation,
are prerequisites; missing prerequisites must be reported, not silently
treated as success. Unit tests are outside this design and are created
separately.

## Alternatives and tradeoffs

- **Subclass and duplicate Apollo setup/config mapping in test code:** avoids
  even a small Apollo refactor, but can pass while production flags remain
  broken. Rejected for tests claiming production CLI fidelity.
- **Use Juno `input_type` discovery directly:** useful when a module's inputs
  exactly match Juno's supported conventions; insufficient for this module's
  mixed per-sample and shared inputs.
- **Call `Pipeline.run()` with dummy FASTQs:** retains sample discovery,
  side effects and full-workflow initialization; rejected.
- **Pass hand-written Snakemake config without Apollo parsing:** useful for
  narrow rule tests, but does not test the public CLI.

## Scope and approval

No juno-library modification is proposed. The small Apollo configuration seam,
real hierarchical CLI mapping, and the identified filter fixes are necessary
to prove CLI-to-output behavior; they change production code and require
implementation review. This document proposes a design only.
