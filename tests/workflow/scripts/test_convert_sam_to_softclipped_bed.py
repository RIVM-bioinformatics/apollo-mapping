import argparse
import importlib.util
import re
import runpy
import subprocess
import sys
from pathlib import Path
from unittest.mock import Mock

import pytest


SCRIPT_PATH = (
    Path(__file__).resolve().parents[3]
    / "workflow"
    / "scripts"
    / "convert-sam-to-softclipped-bed.py"
)
COLUMNS = ["chrom", "sta", "end", "name", "score", "strand", "cigar", "orig"]
HEADER = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n"


@pytest.fixture
def script():
    spec = importlib.util.spec_from_file_location("convert_sam_to_bed", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def mock_conversion(monkeypatch, script):
    def configure(bed_output: str = "", *, returncode: int = 0, error: bytes = b""):
        monkeypatch.setattr(
            script, "read_genome_dict_from_sambam_file", lambda _: {"chr1": 1000}
        )
        process = Mock(returncode=returncode)
        process.communicate.return_value = (bed_output.encode(), error)
        popen = Mock(return_value=process)
        monkeypatch.setattr(script.subprocess, "Popen", popen)
        return popen

    return configure


def test_read_genome_dict_from_header(monkeypatch, script):
    process = Mock()
    process.communicate.return_value = (HEADER, "")
    popen = Mock(return_value=process)
    monkeypatch.setattr(script.subprocess, "Popen", popen)

    assert script.read_genome_dict_from_sambam_file(Path("reads.bam")) == {
        "chr1": 1000,
        "chr2": 500,
    }
    assert popen.call_args.args[0] == ["samtools", "view", "-H", Path("reads.bam")]


@pytest.mark.parametrize(
    ("cigar", "strand", "start", "end", "expected"),
    [
        pytest.param("10S90M", "+", 100, 190, [(90, 100)], id="forward-left"),
        pytest.param("10S90M", "-", 100, 190, [(90, 100)], id="reverse-left"),
        pytest.param("90M10S", "+", 100, 190, [(190, 200)], id="forward-right"),
        pytest.param("90M10S", "-", 100, 190, [(190, 200)], id="reverse-right"),
        pytest.param("10S90M", "+", 3, 93, [(0, 3)], id="clip-at-start"),
        pytest.param("90M10S", "+", 905, 995, [(995, 1000)], id="clip-at-end"),
        pytest.param("10S90M", "+", 0, 90, [], id="clip-outside-start"),
        pytest.param("90M10S", "-", 910, 1000, [], id="clip-outside-end"),
    ],
)
def test_convert_clipping_coordinates(
    script, mock_conversion, cigar, strand, start, end, expected
):
    bed = f"chr1\t{start}\t{end}\tread1\t60\t{strand}\t{cigar}\n"
    mock_conversion(bed)

    result = script.sam2softclippedbed(Path("reads.bam"))

    assert result.columns.tolist() == COLUMNS
    assert result.to_dict("records") == [
        {
            "chrom": "chr1",
            "sta": left,
            "end": right,
            "name": "read1",
            "score": 60,
            "strand": strand,
            "cigar": cigar,
            "orig": f"{start},{end}",
        }
        for left, right in expected
    ]


@pytest.mark.parametrize(
    ("allow_dual_side_clipped", "expected"),
    [
        pytest.param(None, [], id="default"),
        pytest.param(False, [], id="disabled"),
        pytest.param(True, [(95, 100), (190, 200)], id="enabled"),
    ],
)
def test_dual_side_clipping_option(
    script, mock_conversion, allow_dual_side_clipped, expected
):
    mock_conversion("chr1\t100\t190\tdual\t60\t-\t5S90M10S\n")
    options = (
        {}
        if allow_dual_side_clipped is None
        else {"allow_dual_side_clipped": allow_dual_side_clipped}
    )

    result = script.sam2softclippedbed(Path("reads.bam"), **options)

    assert result.columns.tolist() == COLUMNS
    assert list(result[["sta", "end"]].itertuples(index=False, name=None)) == expected


@pytest.mark.parametrize("allow_dual_side_clipped", [False, True])
def test_dual_side_option_preserves_one_sided_reads(
    script, mock_conversion, allow_dual_side_clipped
):
    mock_conversion(
        "chr1\t100\t190\tdual\t60\t-\t5S90M10S\nchr1\t300\t390\tsingle\t60\t+\t10S90M\n"
    )

    result = script.sam2softclippedbed(
        Path("reads.bam"), allow_dual_side_clipped=allow_dual_side_clipped
    )

    expected = [("single", 290, 300)]
    if allow_dual_side_clipped:
        expected = [("dual", 95, 100), ("dual", 190, 200), *expected]
    assert list(result[["name", "sta", "end"]].itertuples(index=False, name=None)) == (
        expected
    )


def test_empty_result_has_columns_and_excludes_hard_clipping(script, mock_conversion):
    popen = mock_conversion()

    result = script.sam2softclippedbed(Path("reads.bam"))

    assert result.empty
    assert result.columns.tolist() == COLUMNS
    command = popen.call_args.args[0]
    assert 'cigar =~ "S"' in command
    assert 'cigar !~ "H"' in command


@pytest.mark.parametrize(
    ("returncode", "error"),
    [(1, b"conversion failed"), (0, b"conversion failed")],
    ids=["nonzero-exit", "pipeline-error"],
)
def test_empty_conversion_failure_is_reported(
    script, mock_conversion, returncode, error
):
    mock_conversion(returncode=returncode, error=error)

    with pytest.raises(RuntimeError, match="conversion failed"):
        script.sam2softclippedbed(Path("reads.bam"))


@pytest.mark.parametrize(
    ("filename", "validator"),
    [
        ("reads.sam", "naive_is_headered_sam_file"),
        ("reads.bam", "naive_is_headered_bam_file"),
    ],
)
def test_headered_file_validator_accepts_matching_extension(
    tmp_path, monkeypatch, script, filename, validator
):
    path = tmp_path / filename
    path.touch()
    monkeypatch.setattr(
        script.subprocess,
        "run",
        Mock(return_value=subprocess.CompletedProcess([], 0, stdout=HEADER, stderr="")),
    )

    assert getattr(script, validator)(argparse.ArgumentParser(), str(path)) == path


@pytest.mark.parametrize(
    ("filename", "exists", "stdout", "stderr", "message"),
    [
        ("missing.sam", False, HEADER, "", "not a file"),
        ("reads.txt", True, HEADER, "", "not a SAM/BAM file"),
        ("reads.sam", True, "", "invalid", "not a \\(headered\\) SAM/BAM file"),
        ("reads.sam", True, "", "", "not a headered SAM/BAM file"),
    ],
    ids=["missing-file", "wrong-extension", "samtools-error", "missing-header"],
)
def test_headered_file_validator_rejects_invalid_input(
    tmp_path, monkeypatch, capsys, script, filename, exists, stdout, stderr, message
):
    path = tmp_path / filename
    if exists:
        path.touch()
    monkeypatch.setattr(
        script.subprocess,
        "run",
        Mock(
            return_value=subprocess.CompletedProcess(
                [], 0, stdout=stdout, stderr=stderr
            )
        ),
    )

    with pytest.raises(SystemExit) as exit_info:
        script.naive_is_headered_sambam_file(argparse.ArgumentParser(), str(path))

    assert exit_info.value.code == 2
    assert re.search(message, capsys.readouterr().err)


def test_cli_outputs_bed(monkeypatch, tmp_path, capsys):
    path = tmp_path / "reads.sam"
    path.touch()
    monkeypatch.setattr(sys, "argv", [str(SCRIPT_PATH), str(path)])
    monkeypatch.setattr(
        subprocess,
        "run",
        Mock(return_value=subprocess.CompletedProcess([], 0, stdout=HEADER, stderr="")),
    )
    header_process = Mock()
    header_process.communicate.return_value = (HEADER, "")
    bed_process = Mock(returncode=0)
    bed_process.communicate.return_value = (
        b"chr1\t100\t190\tread1\t60\t-\t10S90M\n"
        b"chr1\t200\t290\tdual\t60\t+\t5S90M10S\n",
        b"",
    )
    monkeypatch.setattr(
        subprocess, "Popen", Mock(side_effect=[header_process, bed_process])
    )

    runpy.run_path(str(SCRIPT_PATH), run_name="__main__")

    assert (
        capsys.readouterr().out == "chr1\t90.0\t100.0\tread1\t60\t-\t10S90M\t100,190\n"
    )
