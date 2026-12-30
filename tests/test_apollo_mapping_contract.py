"""Focused contracts for Apollo reference resolution and dataset validation."""

from pathlib import Path

import pandas as pd
import pytest

import apollo_mapping
from apollo_mapping import ApolloMapping


def test_species_choice_reaches_snakemake_user_parameters(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    reference_dir = tmp_path / "reference"
    monkeypatch.setitem(apollo_mapping.CONFIG, "apollo_reference_db_dir", reference_dir)
    species_df = pd.DataFrame(
        {
            "species": ["Candida auris"],
            "reference": ["GCA_002759435.3"],
            "cladegroup": ["cauris"],
            "clade": ["Candida auris"],
        }
    )
    assembly_df = pd.DataFrame(
        {
            "species": ["Candida auris"],
            "reference": ["GCA_002759435.3"],
            "cladegroup": ["cauris"],
            "clade": ["Candida auris"],
            "is_primary": [True],
            "fasta": ["candida_auris.fa"],
        }
    )
    monkeypatch.setattr(
        apollo_mapping,
        "read_reference_species_df",
        lambda: species_df.copy(deep=True),
    )
    monkeypatch.setattr(
        apollo_mapping,
        "read_reference_species_and_assembly_df",
        lambda: assembly_df.copy(deep=True),
    )

    input_dir = tmp_path / "input"
    output_dir = tmp_path / "output"
    pipeline = ApolloMapping(
        argv=[
            "--input",
            str(input_dir),
            "--output",
            str(output_dir),
            "--workdir",
            str(tmp_path),
            "--local",
            "--no-containers",
            "--skip-kraken",
            "--skip-reference-selection",
            "--species",
            "Candida auris",
            "--snakemake-args",
            "cores=2",
        ]
    )
    index_path = reference_dir / "mmidx" / "species.mmidx"
    monkeypatch.setattr(pipeline, "_get_mmidx_path", lambda: str(index_path))

    with pytest.warns(
        UserWarning,
        match="do_exterior_fasta_argument_transformation need implementation",
    ):
        args = pipeline._parse_args()
    pipeline.prepare_apollo_workflow_config(args)

    expected_reference = reference_dir / "refs" / "candida_auris.fa"
    assert pipeline.forced_species == "candida_auris"
    assert pipeline.species_reference == str(expected_reference)
    assert pipeline.user_parameters["forced_species"] == "candida_auris"
    assert pipeline.user_parameters["species_reference"] == str(expected_reference)
    assert pipeline.user_parameters["identify_species_index"] == str(index_path)
    assert pipeline.user_parameters["apollo_reference_dir"] == str(reference_dir)
    assert pipeline.snakemake_args["cores"] == 2


def test_missing_identify_species_index_is_reported_as_cli_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    reference_dir = tmp_path / "reference"
    for subdirectory in ("WGS", "refs", "mmidx", "NUCCORE"):
        directory = reference_dir / subdirectory
        directory.mkdir(parents=True)
        (directory / ".placeholder").touch()

    (reference_dir / "refs" / "reference.fa").write_text(
        ">reference\nACGT\n", encoding="utf-8"
    )
    (reference_dir / "reference_assembly_data.tsv").write_text(
        "reference\ttaxid\tMT_num\tMT_assembly\tMT_accession\tMT_length"
        "\tMT_source\tfasta\n"
        "GCA_123456789.1\t123\t1\tmitochondrion.fa\tNC_000001.1\t100"
        "\tincluded\treference.fa\n",
        encoding="utf-8",
    )
    monkeypatch.setitem(apollo_mapping.CONFIG, "apollo_reference_db_dir", reference_dir)
    pipeline = ApolloMapping()

    with pytest.raises(SystemExit) as exc_info:
        pipeline._get_mmidx_path()

    assert exc_info.value.code == 2
    assert "can't find proper minimap2 index" in capsys.readouterr().err
