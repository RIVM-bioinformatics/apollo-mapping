import ast
import inspect
import re
from pathlib import Path
from string import Formatter
import pytest
import tempfile
from typing import Literal
import yaml
import warnings

from snakemake.workflow import Workflow
from snakemake.rules import Rule
from snakemake.io import Wildcards
from snakemake.io import load_configfile



# =====================================================================
# 0. Configuration
# =====================================================================


# defined params: that don't influence the workflow execution of the bio-tool
IGNORED_PARAMS: set[str] = {
    "conda_not_needed",
    "container_not_needed",
}


# =====================================================================
# 1. Core Helper Functions
# =====================================================================

class AutoConfig(dict):
    """
    A recursive self-populating config dictionary for static Snakefile parsing.
    Any missing key access returns a nested AutoConfig that safely supports
    dict-chaining (`config['a']['b']`), `int()`, `float()`, `str()`, path `/`, and `+`.
    """
    def __init__(self, initial: dict | None = None, name: str = "dummy"):
        super().__init__()
        self._name = name
        if initial:
            for k, v in initial.items():
                self[k] = AutoConfig(v, name=str(k)) if isinstance(v, dict) else v

    def __missing__(self, key):
        child = AutoConfig(name=str(key))
        self[key] = child
        return child

    def __int__(self):
        return 1

    def __float__(self):
        return 1.0

    def __str__(self):
        return f"/{self._name}"

    def __fspath__(self):
        return f"/{self._name}"

    def __add__(self, other):
        return str(self) + str(other)

    def __radd__(self, other):
        return str(other) + str(self)

    def __truediv__(self, other):
        return Path(str(self)) / other



def load_snakemake_workflow(snakefile_path: str | Path, config: dict | None = None) -> Workflow:
    """Load a Snakefile into a Workflow object across Snakemake 7, 8, and 9."""
    snakefile = Path(snakefile_path).resolve()
    if not snakefile.exists():
        raise FileNotFoundError(f"Snakefile not found at: {snakefile}")

    cfg = config or {}

    try:
        # Snakemake 8.x / 9.x signature
        from snakemake.settings.types import ConfigSettings, ResourceSettings, WorkflowSettings
        wf = Workflow(
            config_settings=ConfigSettings(config=cfg),
            resource_settings=ResourceSettings(),
            workflow_settings=WorkflowSettings(),
        )
    except (ImportError, TypeError):
        # Snakemake 7.x signature (target: 7.24.2+)
        wf = Workflow(snakefile=str(snakefile), overwrite_config=cfg)

    ## Snakemake copies `overwrite_config` into a plain OrderedDict (`wf.config`).
    ## Re-wrap `wf.config` AFTER `Workflow.__init__()` so missing keys never raise KeyError!
    #wf.config = AutoConfig(wf.config)
    #wf.globals["config"] = wf.config


    # `wf.config` is a read-only property backed by `wf.globals["config"]`.
    # Wrap the underlying dict directly after `Workflow.__init__()` finishes.
    auto_cfg = AutoConfig(wf.config)
    wf.globals["config"] = auto_cfg
    if hasattr(wf, "_config"):
        wf._config = auto_cfg

    wf.include(str(snakefile))
    return wf


def get_defined_param_names(rule: Rule) -> set[str]:
    """
    Extract all named parameter keys defined in a rule's `params:` directive.

    Supports:
    - Standard named parameters (e.g., `params: a=1, b=2`)
    - Unpacked dictionaries evaluated at parse time (e.g., `params: **get_params()`)
    - Callable param functions depending only on `wildcards` and global variables
      (e.g., `params: get_params` where `def get_params(wildcards): return {...}`)

    WARNING:
    If a callable param function attempts to read files from disk (e.g., opening
    YAML/JSON/input files) or expects `input` / specific wildcard attributes to be
    populated at runtime, static inspection will emit a `UserWarning` and skip
    checking that callable's return keys.
    """
    defined_names: set[str] = set()

    # 1. Standard named params (including unpacked dicts like `**get_params()`)
    if hasattr(rule.params, "_names"):
        defined_names.update(rule.params._names.keys())

    # 2. Callable param functions (e.g., `params: get_params`)
    for item in rule.params:
        if callable(item):
            try:
                dummy_wc = Wildcards()
                res = item(dummy_wc)
                if isinstance(res, dict):
                    defined_names.update(res.keys())
            except Exception as e:
                func_name = getattr(item, "__name__", repr(item))
                warnings.warn(
                    f"Rule '{rule.name}' has a callable param function '{func_name}' "
                    f"that cannot be statically inspected ({e}); skipping dynamic param check.",
                    UserWarning,
                    stacklevel=2,
                )

    return defined_names


def get_used_params_in_shell(shellcmd: str) -> set[str]:
    """Parse `{params.x}` and `{params[x]}` out of a shell string."""
    used = set()
    formatter = Formatter()

    for _, field_name, _, _ in formatter.parse(shellcmd):
        if not field_name:
            continue
        match = re.match(r"^params(?:\.([a-zA-Z_]\w*)|\[['\"]?([a-zA-Z_]\w*)['\"]?\])", field_name)
        if match:
            param_name = match.group(1) or match.group(2)
            used.add(param_name)

    return used


def get_used_params_in_run(run_func) -> set[str]:
    """Parse `params.x` and `params['x']` out of a compiled `run:` function using AST."""
    used = set()
    try:
        source = inspect.cleandoc(inspect.getsource(run_func))
        tree = ast.parse(source)
    except (OSError, TypeError, SyntaxError):
        return used

    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute):
            if isinstance(node.value, ast.Name) and node.value.id == "params":
                used.add(node.attr)
        elif isinstance(node, ast.Subscript):
            if isinstance(node.value, ast.Name) and node.value.id == "params":
                if isinstance(node.slice, ast.Constant) and isinstance(node.slice.value, str):
                    used.add(node.slice.value)

    return used


def check_rule_params_usage(
        rule: Rule,
        ignored_params: set[str] | None = None,
) -> None:
    """Core assertion logic for validating a single Snakemake rule."""
    if rule.script or rule.notebook or rule.wrapper:
        pytest.skip(f"Rule '{rule.name}' delegates execution to an external script/wrapper.")

    ignored = IGNORED_PARAMS if ignored_params is None else ignored_params
    defined_params = get_defined_param_names(rule) - ignored
    if not defined_params:
        return


    used_params = set()
    if rule.shellcmd:
        used_params.update(get_used_params_in_shell(rule.shellcmd))
    elif rule.run_func:
        used_params.update(get_used_params_in_run(rule.run_func))

    unused_params = defined_params - used_params
    assert not unused_params, (
        f"Rule '{rule.name}' defines unused params: {sorted(unused_params)}. "
        f"(Defined: {sorted(defined_params)}, Used: {sorted(used_params)})"
    )


# =====================================================================
# 2. Mock Sample Sheet & Shared Fixtures
# =====================================================================

def make_mock_samplesheet(
    flavour: Literal["illumina_PE_empty"] = "illumina_PE_empty",
    output_dir: Path | None = None,
) -> Path:
    """
    Generate a mock `sample_sheet.yaml` pointing to existing test FASTQ fixtures.
    """
    fixture_dir = (Path("tests/fixtures/fastq") / flavour).resolve()
    if not fixture_dir.is_dir():
        raise FileNotFoundError(f"Fixture directory not found: {fixture_dir}")

    samples: dict[str, dict[str, str]] = {}
    for r1_path in sorted(fixture_dir.glob("*_1.fq.gz")):
        sample_id = r1_path.name.removesuffix("_1.fq.gz")
        r2_path = fixture_dir / f"{sample_id}_2.fq.gz"
        if not r2_path.exists():
            raise FileNotFoundError(f"Missing paired R2 file for {sample_id}: {r2_path}")

        samples[sample_id] = {
            "R1": str(r1_path),
            "R2": str(r2_path),
        }

    if not samples:
        raise ValueError(f"No *_1.fq.gz fixture files found in {fixture_dir}")

    target_dir = output_dir or Path(tempfile.mkdtemp(prefix="snakemake_test_"))
    sheet_path = target_dir / f"sample_sheet_{flavour}.yaml"
    with sheet_path.open("w") as f:
        yaml.safe_dump(samples, f, sort_keys=False)

    return sheet_path


def _get_default_test_config() -> dict:
    """
    Load workflow parameter files and inject the mock sample sheet and output.
    """
    params_file = Path("config/pipeline_parameters.yaml")
    if not params_file.exists():
        raise FileNotFoundError(f"Expected pipeline parameters file not found: {params_file.resolve()}")

    cfg = load_configfile(Path("config/tool_parameters.yaml"))
    cfg.update(load_configfile(params_file))

    tmp_dir = Path(tempfile.mkdtemp(prefix="snakemake_test_"))
    mock_sheet = make_mock_samplesheet(flavour="illumina_PE_empty", output_dir=tmp_dir)

    cfg["sample_sheet"] = str(mock_sheet)
    cfg["output_dir"] = str(tmp_dir / "results")
    return cfg


# =====================================================================
# 3. Shared Fixtures (Move to conftest.py if sharing across test files)
# =====================================================================

@pytest.fixture(scope="session")
def workflow() -> Workflow:
    """Shared session-scoped fixture loading the main project Snakefile."""
    return load_snakemake_workflow("Snakefile", config=_get_default_test_config())



def pytest_generate_tests(metafunc: pytest.Metafunc) -> None:
    """Dynamically parametrize tests requesting `workflow_rule` from the Snakefile."""
    if "workflow_rule" in metafunc.fixturenames:
        wf = load_snakemake_workflow("Snakefile", config=_get_default_test_config())
        metafunc.parametrize("workflow_rule", wf.rules, ids=lambda r: r.name)


# =====================================================================
# 4. Project Workflow Validation Tests
# =====================================================================

def test_all_project_rule_params_are_used(workflow_rule):
    """Verify every rule in the main Snakefile uses all of its defined params."""
    check_rule_params_usage(workflow_rule)


# =====================================================================
# 5. Meta-Tests (Unit Tests for the Test Helpers & Loader)
# =====================================================================

class TestWorkflowLoader:
    def test_load_missing_snakefile_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_snakemake_workflow(tmp_path / "NonExistentSnakefile")

    def test_load_valid_snakefile_with_config(self, tmp_path):
        sf = tmp_path / "Snakefile"
        sf.write_text(
            'rule hello:\n'
            '    output: config["out_file"]\n'
            '    shell: "touch {output}"\n'
        )
        wf = load_snakemake_workflow(sf, config={"out_file": "result.txt"})
        assert len(wf.rules) == 1
        rule = next(iter(wf.rules))
        assert rule.name == "hello"
        assert rule.output == ["result.txt"]


class TestParamUsageValidation:
    def test_unused_shell_param_raises_assertion_error(self, tmp_path):
        sf = tmp_path / "Snakefile"
        sf.write_text(
            'rule bad_shell:\n'
            '    output: "out.txt"\n'
            '    params:\n'
            '        used_param="foo",\n'
            '        unused_param="bar"\n'
            '    shell: "echo {params.used_param} > {output}"\n'
        )
        wf = load_snakemake_workflow(sf)
        rule = next(iter(wf.rules))
        with pytest.raises(AssertionError, match="unused_param"):
            check_rule_params_usage(rule)

    def test_unused_run_param_raises_assertion_error(self, tmp_path):
        sf = tmp_path / "Snakefile"
        sf.write_text(
            'rule bad_run:\n'
            '    output: "out.txt"\n'
            '    params:\n'
            '        used_param="foo",\n'
            '        unused_run_param="bar"\n'
            '    run:\n'
            '        with open(output[0], "w") as f:\n'
            '            f.write(params.used_param)\n'
        )
        wf = load_snakemake_workflow(sf)
        rule = next(iter(wf.rules))
        with pytest.raises(AssertionError, match="unused_run_param"):
            check_rule_params_usage(rule)

    def test_unused_callable_func_param_raises_assertion_error(self, tmp_path):
        """Tests callable param functions depending on wildcards and globals."""
        sf = tmp_path / "Snakefile"
        sf.write_text(
            'GLOBAL_MIN_QUAL = 10\n'
            'def get_params(wildcards):\n'
            '    return {\n'
            '        "min_QUAL": GLOBAL_MIN_QUAL,\n'
            '        "unused_max_QUAL": 100,\n'
            '    }\n'
            '\n'
            'rule filter_variants:\n'
            '    input: "a.vcf"\n'
            '    output: "filtered.vcf"\n'
            '    params: get_params\n'
            '    shell:\n'
            '        "bcftools view -i \'QUAL>{params.min_QUAL}\' {input} > {output}"\n'
        )
        wf = load_snakemake_workflow(sf)
        rule = next(iter(wf.rules))
        with pytest.raises(AssertionError, match="unused_max_QUAL"):
            check_rule_params_usage(rule)

    def test_all_params_used_passes(self, tmp_path):
        sf = tmp_path / "Snakefile"
        sf.write_text(
            'rule good_rule:\n'
            '    output: "out.txt"\n'
            '    params:\n'
            '        a=1,\n'
            '        b=2\n'
            '    shell: "echo {params.a} {params[b]} > {output}"\n'
        )
        wf = load_snakemake_workflow(sf)
        rule = next(iter(wf.rules))
        check_rule_params_usage(rule) # Should not raise

