import importlib
import runpy
from pathlib import Path
from types import SimpleNamespace

import pytest


SCRIPT_PATH = (
    Path(__file__).resolve().parents[3] / "workflow" / "scripts" / "filter_variants.py"
)


@pytest.fixture
def build_command(monkeypatch):
    commands = []
    shell_module = importlib.import_module("snakemake.shell")
    monkeypatch.setattr(shell_module, "shell", commands.append)

    def run(
        *,
        ref_type="species",
        multiclade=False,
        omit_qual=False,
        omit_cov=False,
        no_bounds=False,
    ):
        threshold = None if no_bounds else 10
        params = SimpleNamespace(
            ths=dict.fromkeys(("min_QUAL", "max_QUAL", "min_DP", "max_DP"), threshold),
            trigger_multiclade_masking_workflow=str(multiclade),
            omit_qual_thresholding=omit_qual,
            omit_cov_thresholding=omit_cov,
            omit_qual_thresholding_species=False,
            omit_qual_thresholding_strain=False,
            omit_cov_thresholding_species=False,
            omit_cov_thresholding_strain=False,
        )
        context = SimpleNamespace(
            params=params,
            input=SimpleNamespace(),
            output=SimpleNamespace(),
            log="filter.log",
            wildcards=SimpleNamespace(ref_type=ref_type),
        )
        runpy.run_path(str(SCRIPT_PATH), init_globals={"snakemake": context})
        return commands[-1]

    return run


@pytest.mark.parametrize(
    ("options", "omitted", "retained"),
    [
        ({"omit_qual": True}, "QualFit", "CovFit"),
        ({"omit_cov": True}, "CovFit", "QualFit"),
    ],
)
def test_global_omit_flags_suppress_only_their_filter(
    build_command, options, omitted, retained
):
    command = build_command(**options)

    assert f"-s {omitted}" not in command
    assert f"-s {retained}" in command


@pytest.mark.parametrize("no_bounds", (False, True), ids=("omitted", "no-bounds"))
def test_mandatory_filters_write_output_when_optional_filters_disabled(
    build_command, no_bounds
):
    command = build_command(
        no_bounds=no_bounds, omit_qual=not no_bounds, omit_cov=not no_bounds
    )

    assert "-s Indel" in command
    assert "-s Complex -m+ -o {output.vcf}" in command
    assert "-s QualFit" not in command
    assert "-s CovFit" not in command
    assert command.endswith(" > {log} 2>&1")


@pytest.mark.parametrize("ref_type", ("species", "strain"))
@pytest.mark.parametrize("multiclade", (False, True))
def test_blacklist_only_applies_to_multiclade_species(
    build_command, ref_type, multiclade
):
    command = build_command(ref_type=ref_type, multiclade=multiclade)

    expected = multiclade and ref_type == "species"
    assert ("bcftools annotate -a {input.bed}" in command) is expected
    assert ("-s Blacklisted" in command) is expected
