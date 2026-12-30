# Design: audit translated tool parameters

## Goal and scope

Record the effective values of the tool options handled by
`ApolloMapping._prepare_tool_specific_arguments()` without changing Juno or
adding a duplicate set of values to Snakemake's `config`.

The audit includes those options' defaults as well as CLI overrides. Other
settings in `config/tool_parameters.yaml` are outside this design. The
existing `_ADDED_ATTRIBUTES` instance-reuse issue is also outside its scope.

Make filter-variant settings follow the same `module.rule.argument` structure
in both the live workflow configuration and the audit. Split the existing
filter rule into `filter_variants_species` and `filter_variants_strain`;
retain the species/strain suffixes on their argument names.

## Why an audit-only file is needed

Juno writes `user_parameters` to a YAML file and passes that file to Snakemake
as a config file, alongside `snakemake_config` as the direct config. Snakemake
merges both into the Snakefile's `config`. Therefore, putting a nested copy
in `user_parameters["tool_parameters"]` would also expose that copy to the
workflow.

Instead, write a separate `tool_parameters.yaml` in Juno's audit directory.
It is an audit output only: do not pass it as a Snakemake config file or add
it to `user_parameters`.

## Responsibilities and flow

`ApolloMapping` owns the Apollo-specific translation and audit snapshot; Juno
continues to own the audit directory and its existing audit files. The module
test runner continues to reuse Apollo's configuration preparation and does
not run Juno's audit lifecycle.

1. Define defaults for the managed options in `config/tool_parameters.yaml`.
   Move the existing filter thresholds and their omit-flag defaults into
   `filter_variants.filter_variants_species` and
   `filter_variants.filter_variants_strain`, respectively.
2. Register the filtering options against the `filter_variants` module and
   their corresponding real rules. Preserve existing CLI option names and
   ensure aliases populate the same canonical argument.
3. Load workflow defaults. Prepare the effective, managed tool parameters
   once from those defaults and parsed arguments. Use the same translation
   and validation for workflow settings and the audit snapshot; do not
   maintain a second argument-mapping implementation or parse CLI arguments
   twice.
4. Apply those values to `snakemake_config`, preserving other tool settings,
   pipeline settings, and current precedence. Keep an independent deep copy
   of the managed values for the audit. Later changes to either dictionary
   must not change the other.
5. Split the filter rule as described below and update its shared threshold
   helper and parameter declarations to read the new paths. Preserve existing
   filtering behavior; handling of `NA` is addressed separately.
6. Leave `user_parameters` and its file's role unchanged. In particular, do
   not add an audit snapshot to this file.
7. Override Juno's `_generate_audit_trail()` in `ApolloMapping`. Call the
   parent implementation, write the snapshot to `tool_parameters.yaml` in
   the audit directory, append that path to the returned audit-file list, and
   propagate write or serialization errors.

The snapshot records values after Apollo configuration preparation and before
Snakemake executes. It is not a claim about changes that a Snakefile or a
tool might make later. Juno controls when the audit hook runs: currently it
is called when the run is not a dry run or when `unlock` is set.

## Audit shape

Use the same module, rule, argument paths and value types in the workflow and
the audit. For example, the audit file contains:

```yaml
clean_fastq:
  clean_fastq:
    mean_quality_threshold: 31
    window_size: 5
    minimum_length: 50
filter_variants:
  filter_variants_species:
    min_ppf_QUAL_species: 0.001
    max_ppf_QUAL_species: 0.999
    min_ppf_DP_species: 0.001
    max_ppf_DP_species: 0.999
    omit_ppf_QUAL_species: false
    omit_ppf_DP_species: false
  filter_variants_strain:
    min_ppf_QUAL_strain: 0.0005
    max_ppf_QUAL_strain: 0.9995
    min_ppf_DP_strain: 0.0005
    max_ppf_DP_strain: 0.9995
    omit_ppf_QUAL_strain: false
    omit_ppf_DP_strain: false
```

The example shows one explicit override and otherwise defaults. A supported
`NA` threshold is recorded as YAML null; omit flags remain booleans. Include
only parameters managed by this translation, not unrelated settings such as
`map_clean_reads.bwa_mem`. Keep the selection and translation together so
future additions to this method cannot silently be omitted from the snapshot.

## Split the filter rule

The current `filter_variants` rule produces both reference types using its
`ref_type` wildcard. If separate species and strain rules hardcode that text
in their outputs, Snakemake will no longer infer a `ref_type` wildcard for
those jobs. Their input patterns, threshold helper, message, log and script
would need corresponding changes; leaving their existing wildcard references
in place would fail.

Keep the wildcard but constrain each rule's output to one value:

```text
species: {sample}_on_{ref_type,species}-labeled.vcf
strain:  {sample}_on_{ref_type,strain}-labeled.vcf
```

The paths still contain the literal words `species` or `strain`, while each
job retains `wildcards.ref_type` for the shared inputs and script. The output
patterns are disjoint.

Define the species rule once and derive the strain rule using Snakemake rule
inheritance, overriding its output constraint. This keeps the common inputs,
parameters and script in one place without adding a generic producer that
competes for the same outputs. A small Snakemake 7 workflow confirmed that
the derived rule inherits the input and that the two output patterns match
only their respective reference types. The complete pipeline DAG still needs
verification. Update the module runner's allowed-rule list and exact DAG
expectations to select the corresponding rule for each case.

## Integration verification

- Extend the existing isolated filter-module integration coverage to compare
  the managed snapshot with the corresponding effective workflow config for
  defaults, partial overrides, an omit flag and an `NA` value. Verify that
  neither `user_parameters` nor the config passed to Snakemake gains an
  audit-only `tool_parameters` key. Verify existing CLI aliases, and exercise
  both filter rules with the reorganized config to preserve filtering results.
  Assert each isolated DAG selects the correct rule, retains the existing
  output paths, and executes no preprocessing.
- Exercise the Apollo audit hook with a temporary audit directory and
  controlled substitutes for unrelated Juno external dependencies. Confirm
  the existing audit files remain intact, the additional YAML is present in
  the returned file list, and its values match the prepared snapshot. Verify
  a write failure propagates.
- Run the existing full-pipeline DAG dry-run checks without changing their
  DAG-specific cases. This design does not add individual tool-parameter or
  preprocessing tests.
- Preserve the filter workflow behavior, including disabled `NA` bounds.
