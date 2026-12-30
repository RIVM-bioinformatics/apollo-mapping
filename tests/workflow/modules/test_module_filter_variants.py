import os
import shutil
from dataclasses import dataclass, replace
from pathlib import Path

import pytest
import yaml

from apollo_mapping import CONFIG
from tests.modulerunner import (
    ApolloModuleRunner,
    ModuleCase,
    ModuleInputs,
)


ROOT = Path(__file__).resolve().parents[3]
FIXTURES = ROOT / "tests" / "fixtures" / "modulescope" / "filter_variants"
SNAKEFILE = ROOT / "tests" / "workflow" / "modules" / "filter_variants.smk"
BASE_ARGS = (
    "--skip-kraken",
    "--skip-reference-selection",
    "--custom-reference",
    str(FIXTURES / "reference.fa"),
)


@dataclass(frozen=True)
class FilterCase(ModuleCase):
    """Describe fixture selection for an isolated variant-filtering run."""

    sample: str = "sample1"
    ref_type: str = "species"
    frozen_fit: str = "no_fit"


class FilterVariantsModuleRunner(ApolloModuleRunner):
    """Stage variant-filtering inputs and select its actual output targets."""

    def prepare_module(self, workdir: Path, case: ModuleCase) -> ModuleInputs:
        """Prepare the sample and upstream outputs for the filter module."""
        if not isinstance(case, FilterCase):
            raise TypeError("FilterVariantsModuleRunner requires a FilterCase")

        (workdir / "workflow").symlink_to(ROOT / "workflow", target_is_directory=True)
        output = workdir / "output"
        sample = case.sample
        ref_type = case.ref_type
        fixture_paths = {
            "variants.vcf": output / f"variants/norm/{ref_type}-{sample}.vcf",
            "prior.yaml": output
            / f"simulated/data/{sample}_on_{ref_type}_priors_COV.yaml",
            "blacklist.bed": output
            / "reference/species/cauris-GCA_002759435.3-blacklist.bed",
            "assigned_reference.yaml": output
            / f"reference/{sample}-assigned_references.yml",
        }
        for source, destination in fixture_paths.items():
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(FIXTURES / source, destination)
        quality_prior = (
            output / f"simulated/data/{sample}_on_{ref_type}_priors_QUAL.yaml"
        )
        shutil.copyfile(FIXTURES / "prior.yaml", quality_prior)

        for metric in ("coverage", "score"):
            destination = (
                output
                / f"curve_fitting/fitted_ppf_table_{ref_type}-{sample}_{metric}.yaml"
            )
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(FIXTURES / f"{case.frozen_fit}.yaml", destination)
        allowed_rules = (
            "filter_variants_species",
            "filter_variants_strain",
            "bcftools_simplify_fails",
            "bcftools_only_pass",
        )
        target = output / f"variants/filtered/{sample}_on_{ref_type}-passed.vcf"
        return ModuleInputs(SNAKEFILE, (str(target),), allowed_rules)


def make_case(
    *args: str, ref_type: str = "species", frozen_fit: str = "no_fit"
) -> FilterCase:
    """Build a local test case, optionally enabling declared Conda environments."""
    prefix = os.environ.get("APOLLO_MODULE_CONDA_PREFIX")
    return FilterCase(
        cli_args=(*BASE_ARGS, *args),
        ref_type=ref_type,
        frozen_fit=frozen_fit,
        use_conda=os.environ.get("APOLLO_MODULE_USE_CONDA", "1") == "1",
        conda_prefix=Path(prefix) if prefix else None,
    )


def read_records(path: Path) -> dict[str, str]:
    """Return VCF record IDs and FILTER values."""
    records = {}
    with path.open(encoding="utf-8") as file:
        for line in file:
            if not line.startswith("#"):
                fields = line.rstrip("\n").split("\t")
                records[fields[2]] = fields[6]
    return records


class TestModuleFilterVariantsInIsolation:
    @pytest.mark.parametrize("selection", ("default", "case", "cli", "case-over-cli"))
    def test_conda_cache_selection(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, selection: str
    ) -> None:
        monkeypatch.chdir(tmp_path)
        case_prefix = (
            Path("case-cache") if selection in ("case", "case-over-cli") else None
        )
        cli_args = (
            ("--prefix", "cli-cache") if selection in ("cli", "case-over-cli") else ()
        )
        case = replace(
            make_case(),
            cli_args=(*BASE_ARGS, *cli_args),
            conda_prefix=case_prefix,
        )
        prefixes: list[object] = []

        def capture_snakemake(snakefile: str, **kwargs: object) -> bool:
            prefixes.append(kwargs["conda_prefix"])
            return True

        monkeypatch.setattr("tests.modulerunner.snakemake.snakemake", capture_snakemake)
        for index in range(2):
            FilterVariantsModuleRunner().run_module(tmp_path / str(index), case)

        expected = (
            tmp_path / "case-cache"
            if case_prefix
            else tmp_path / "cli-cache"
            if cli_args
            else ROOT / ".snakemake" / "conda"
        )
        assert prefixes == [str(expected)] * 2

    @pytest.mark.parametrize(
        ("case", "expected_pass", "expected_filters"),
        [
            pytest.param(
                make_case(),
                {"lower", "middle", "upper"},
                {"low": {"QualFit", "CovFit"}, "high_cov": {"CovFit"}},
                id="default-prior",
            ),
            pytest.param(
                make_case("--max-ppf-DP-species", "0.95"),
                {"lower", "middle"},
                {"upper": {"CovFit"}},
                id="max-depth",
            ),
            pytest.param(
                make_case(
                    "--filter-variants-filter-variants-species-max-ppf-DP-species",
                    "0.95",
                ),
                {"lower", "middle"},
                {"upper": {"CovFit"}},
                id="hierarchical-max-depth",
            ),
            pytest.param(
                make_case(
                    "--max-ppf-DP-species", "0.99", "--min-ppf-QUAL-species", "0.01"
                ),
                {"middle"},
                {"lower": {"QualFit"}, "upper": {"CovFit"}},
                id="combined-thresholds",
            ),
            pytest.param(
                make_case("--max-ppf-DP-species", "NA"),
                {"lower", "middle", "upper", "high_cov"},
                {"high_cov": {"PASS"}},
                id="disable-upper-depth",
            ),
            pytest.param(
                make_case("--min-ppf-DP-species", "NA"),
                {"lower", "middle", "upper", "low_cov"},
                {"low_cov": {"PASS"}},
                id="disable-lower-depth",
            ),
            pytest.param(
                make_case("--min-ppf-QUAL-species", "NA"),
                {"lower", "middle", "upper", "low_qual"},
                {"low_qual": {"PASS"}},
                id="disable-lower-quality",
            ),
            pytest.param(
                make_case("--max-ppf-QUAL-species", "NA"),
                {"lower", "middle", "upper", "high_qual"},
                {"high_qual": {"PASS"}},
                id="disable-upper-quality",
            ),
            pytest.param(
                make_case(
                    "--min-ppf-QUAL-species",
                    "NA",
                    "--max-ppf-QUAL-species",
                    "NA",
                ),
                {"lower", "middle", "upper", "low_qual", "high_qual"},
                {"low_qual": {"PASS"}, "high_qual": {"PASS"}, "low": {"CovFit"}},
                id="disable-both-quality-bounds",
            ),
            pytest.param(
                make_case("--omit-ppf-DP-species"),
                {"lower", "middle", "upper", "low_cov", "high_cov"},
                {"high_cov": {"PASS"}},
                id="omit-depth",
            ),
            pytest.param(
                make_case("--omit-ppf-QUAL-species"),
                {"lower", "middle", "upper", "low_qual", "high_qual"},
                {"high_qual": {"PASS"}},
                id="omit-quality",
            ),
            pytest.param(
                make_case(frozen_fit="fitted"),
                {"middle"},
                {"lower": {"QualFit", "CovFit"}},
                id="fitted-tables",
            ),
            pytest.param(
                make_case("--max-ppf-DP-strain", "0.95", ref_type="strain"),
                {"low", "low_cov", "low_qual", "lower", "middle"},
                {"upper": {"CovFit"}},
                id="strain-threshold",
            ),
            pytest.param(
                make_case("--max-ppf-DP-strain", "NA", ref_type="strain"),
                {"low", "low_cov", "low_qual", "lower", "middle", "upper", "high_cov"},
                {"high_cov": {"PASS"}, "high": {"QualFit"}},
                id="strain-disable-upper-depth",
            ),
            pytest.param(
                make_case(
                    "--filter-variants-filter-variants-strain-omit-ppf-DP-strain",
                    ref_type="strain",
                ),
                {"low", "low_cov", "low_qual", "lower", "middle", "upper", "high_cov"},
                {"high_cov": {"PASS"}, "high_qual": {"QualFit"}},
                id="strain-omit-depth",
            ),
            pytest.param(
                make_case("--omit-ppf-QUAL-strain", ref_type="strain"),
                {"low", "low_cov", "low_qual", "lower", "middle", "upper", "high_qual"},
                {"high_qual": {"PASS"}, "high_cov": {"CovFit"}},
                id="strain-omit-quality",
            ),
        ],
    )
    def test_filter_cases(
        self,
        tmp_path: Path,
        case: FilterCase,
        expected_pass: set[str],
        expected_filters: dict[str, set[str]],
    ) -> None:
        run = FilterVariantsModuleRunner().run_module(tmp_path, case)

        labeled = (
            tmp_path
            / "output"
            / "variants"
            / "filtered"
            / (f"{case.sample}_on_{case.ref_type}-labeled.vcf")
        )
        records = read_records(labeled)
        assert set(read_records(Path(run.targets[0]))) == expected_pass
        for record_id, labels in expected_filters.items():
            assert set(records[record_id].split(";")) == labels

    def test_cli_thresholds_reach_workflow_config(self, tmp_path: Path) -> None:
        case = make_case(
            "--max-ppf-DP-species",
            "0.99",
            "--min-ppf-QUAL-species",
            "0.01",
            "--max-ppf-DP-strain",
            "NA",
            "--omit-ppf-DP-species",
            "--omit-ppf-QUAL-strain",
        )
        pipeline = FilterVariantsModuleRunner()
        run = pipeline.run_module(tmp_path, case)
        assert run.config["filter_variants"]["filter_variants_species"] == {
            "min_ppf_QUAL_species": 0.01,
            "max_ppf_QUAL_species": 0.999,
            "min_ppf_DP_species": 0.001,
            "max_ppf_DP_species": 0.99,
            "omit_ppf_QUAL_species": False,
            "omit_ppf_DP_species": True,
        }
        strain_config = run.config["filter_variants"]["filter_variants_strain"]
        assert strain_config["max_ppf_DP_strain"] is None
        assert strain_config["omit_ppf_QUAL_strain"] is True
        assert (
            pipeline._tool_parameters_for_audit["filter_variants"]
            == (run.config["filter_variants"])
        )
        assert "tool_parameters" not in run.config
        assert "tool_parameters" not in run.user_parameters

        strain_config["omit_ppf_QUAL_strain"] = False
        assert (
            pipeline._tool_parameters_for_audit["filter_variants"][
                "filter_variants_strain"
            ]["omit_ppf_QUAL_strain"]
            is True
        )
        pipeline._tool_parameters_for_audit["filter_variants"][
            "filter_variants_species"
        ]["max_ppf_DP_species"] = 0.95
        assert (
            run.config["filter_variants"]["filter_variants_species"][
                "max_ppf_DP_species"
            ]
            == 0.99
        )

    @pytest.mark.parametrize("ref_type", ("species", "strain"))
    @pytest.mark.parametrize("metric", ("QUAL", "DP"))
    @pytest.mark.parametrize(
        "hierarchical", (False, True), ids=("short", "hierarchical")
    )
    def test_omit_flags_reach_hierarchical_config(
        self,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        ref_type: str,
        metric: str,
        hierarchical: bool,
    ) -> None:
        monkeypatch.setattr(
            "tests.modulerunner.snakemake.snakemake", lambda *args, **kwargs: True
        )
        flag = f"--omit-ppf-{metric}-{ref_type}"
        if hierarchical:
            flag = f"--filter-variants-filter-variants-{ref_type}{flag[1:]}"
        pipeline = FilterVariantsModuleRunner()
        run = pipeline.run_module(tmp_path, make_case(flag, ref_type=ref_type))

        key = f"omit_ppf_{metric}_{ref_type}"
        section = f"filter_variants_{ref_type}"
        assert (
            pipeline._parsed_args.workflowparams["filter_variants"][section][key]
            is True
        )
        for configured_ref_type in ("species", "strain"):
            config = run.config["filter_variants"][
                f"filter_variants_{configured_ref_type}"
            ]
            for configured_metric in ("QUAL", "DP"):
                configured_key = f"omit_ppf_{configured_metric}_{configured_ref_type}"
                assert config[configured_key] is (
                    configured_ref_type == ref_type and configured_metric == metric
                )

    def test_tool_parameters_audit(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(
            "tests.modulerunner.snakemake.snakemake", lambda *args, **kwargs: True
        )
        pipeline = FilterVariantsModuleRunner()
        run = pipeline.run_module(
            tmp_path,
            make_case(
                "--max-ppf-DP-species",
                "0.95",
                "--max-ppf-DP-strain",
                "NA",
                "--omit-ppf-QUAL-strain",
            ),
        )
        pipeline.sample_sheet.write_text("{}\n", encoding="utf-8")

        def write_audit_file(path: Path) -> None:
            path.write_text("existing audit\n", encoding="utf-8")

        monkeypatch.setattr(
            pipeline, "_Pipeline__write_git_audit_file", write_audit_file
        )
        monkeypatch.setattr(
            pipeline, "_Pipeline__write_conda_audit_file", write_audit_file
        )
        monkeypatch.setattr(pipeline, "_write_pipeline_audit_file", write_audit_file)
        audit_files = pipeline._generate_audit_trail()
        audit_path = pipeline.path_to_audit / "tool_parameters.yaml"
        assert audit_path in audit_files
        with audit_path.open(encoding="utf-8") as file:
            audit = yaml.safe_load(file)
        assert audit["filter_variants"] == run.config["filter_variants"]
        assert (
            audit["filter_variants"]["filter_variants_strain"]["max_ppf_DP_strain"]
            is None
        )
        assert (pipeline.path_to_audit / "log_git.yaml").read_text(
            encoding="utf-8"
        ) == "existing audit\n"
        with (pipeline.path_to_audit / "user_parameters.yaml").open(
            encoding="utf-8"
        ) as file:
            assert "tool_parameters" not in yaml.safe_load(file)

        audit_path.unlink()
        audit_path.mkdir()
        with pytest.raises(IsADirectoryError):
            pipeline._generate_audit_trail()

    def test_missing_fixture_fails(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.setattr(__name__ + ".FIXTURES", tmp_path / "missing")
        with pytest.raises(FileNotFoundError):
            FilterVariantsModuleRunner().run_module(tmp_path, make_case())

    def test_missing_fit_fixture_fails(self, tmp_path: Path) -> None:
        with pytest.raises(FileNotFoundError, match="missing_fit.yaml"):
            FilterVariantsModuleRunner().run_module(
                tmp_path, make_case(frozen_fit="missing_fit")
            )

    def test_custom_dataset_does_not_leak_between_runs(self, tmp_path: Path) -> None:
        original_reference = CONFIG["apollo_reference_db_dir"]
        dataset = tmp_path / "reference_dataset"
        dataset.symlink_to(original_reference, target_is_directory=True)
        case = replace(
            make_case(),
            cli_args=("--skip-kraken", "--custom-reference-dataset", str(dataset)),
        )
        run = FilterVariantsModuleRunner().run_module(tmp_path, case)
        assert run.user_parameters["apollo_reference_dir"] == str(dataset)
        assert CONFIG["apollo_reference_db_dir"] == original_reference

    def test_species_blacklist(self, tmp_path: Path) -> None:
        case = FilterCase(
            cli_args=(
                "--species",
                "candida_auris",
                "--trigger-multiclade-masking-workflow",
            ),
            use_conda=os.environ.get("APOLLO_MODULE_USE_CONDA", "1") == "1",
            conda_prefix=(
                Path(os.environ["APOLLO_MODULE_CONDA_PREFIX"])
                if "APOLLO_MODULE_CONDA_PREFIX" in os.environ
                else None
            ),
        )
        run = FilterVariantsModuleRunner().run_module(tmp_path, case)
        labeled = (
            tmp_path
            / "output"
            / "variants"
            / "filtered"
            / "sample1_on_species-labeled.vcf"
        )
        records = read_records(labeled)
        assert "Blacklisted" in records["middle"].split(";")
        assert set(records["middle_indel"].split(";")) == {"Indel", "Blacklisted"}
        assert records["lower"] == "PASS"
        assert "middle" not in read_records(Path(run.targets[0]))

    def test_blacklist_bed_interval_boundaries(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        fixtures = tmp_path / "fixtures"
        shutil.copytree(FIXTURES, fixtures)
        (fixtures / "blacklist.bed").write_text(
            "chr1\t19\t20\nchr1\t30\t40\n", encoding="utf-8"
        )
        monkeypatch.setattr(__name__ + ".FIXTURES", fixtures)
        case = replace(
            make_case(),
            cli_args=(
                "--species",
                "candida_auris",
                "--trigger-multiclade-masking-workflow",
            ),
        )
        FilterVariantsModuleRunner().run_module(tmp_path / "run", case)
        records = read_records(
            tmp_path / "run/output/variants/filtered/sample1_on_species-labeled.vcf"
        )
        assert records["lower"] == "Blacklisted"
        assert records["middle"] == "PASS"
        assert records["middle_indel"] == "Indel"
        assert records["upper"] == "Blacklisted"

    @pytest.mark.parametrize("ref_type", ("species", "strain"))
    def test_filter_dag_excludes_preprocessing_jobs(
        self, tmp_path: Path, caplog: pytest.LogCaptureFixture, ref_type: str
    ) -> None:
        case = replace(make_case(ref_type=ref_type), dryrun=True)
        FilterVariantsModuleRunner().run_module(tmp_path, case)
        job_stats = next(
            record.getMessage()
            for record in caplog.records
            if record.getMessage().startswith("Job stats:")
        )
        rows = (line.split() for line in job_stats.splitlines())
        jobs = {
            row[0]: int(row[1]) for row in rows if len(row) > 1 and row[1].isdigit()
        }
        assert jobs == {
            f"filter_variants_{ref_type}": 1,
            "bcftools_simplify_fails": 1,
            "bcftools_only_pass": 1,
            "total": 3,
        }
