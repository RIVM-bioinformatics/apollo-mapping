"""test fastqc_wrapper.sh (mind the .sh suffix) wrapper script"""

import subprocess
from pathlib import Path

import pytest


SCRIPT_PATH = (
    Path(__file__).resolve().parents[3] / "workflow" / "scripts" / "fastqc_wrapper.sh"
)


@pytest.fixture
def run_wrapper(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    output_dir = tmp_path / "output"
    output_dir.mkdir()

    executable = bin_dir / "fastqc"
    executable.write_text(
        "#!/bin/bash\n"
        'printf \'%s\\0\' "$@" > "$FAKE_TOOL_DIR/fastqc.args"\n'
        "printf '%s\\n' 'fastqc stdout'\n"
        "printf '%s\\n' 'fastqc stderr' >&2\n"
        'if [[ "$FASTQC_EXIT" != 0 ]]; then exit "$FASTQC_EXIT"; fi\n'
        'if [[ "$CREATE_HTML" == 1 ]]; then printf "html\\n" > "$FAKE_HTML"; fi\n'
        'if [[ "$CREATE_ZIP" == 1 ]]; then printf "zip\\n" > "$FAKE_ZIP"; fi\n',
        encoding="utf-8",
    )
    executable.chmod(0o755)
    (bin_dir / "mv").symlink_to("/bin/mv")

    def run(
        filename="sample.fastq.gz",
        basename="sample",
        *,
        html_name="report.html",
        zip_name="report.zip",
        fastqc_exit=0,
        create_html=True,
        create_zip=True,
    ):
        return subprocess.run(
            [
                "/bin/bash",
                str(SCRIPT_PATH),
                f"/reads/{filename}",
                f"{output_dir}/",
                str(output_dir / html_name),
                str(output_dir / zip_name),
                str(tmp_path / "fastqc.log"),
            ],
            env={
                "PATH": str(bin_dir),
                "FAKE_TOOL_DIR": str(tmp_path),
                "FAKE_HTML": str(output_dir / f"{basename}_fastqc.html"),
                "FAKE_ZIP": str(output_dir / f"{basename}_fastqc.zip"),
                "FASTQC_EXIT": str(fastqc_exit),
                "CREATE_HTML": str(int(create_html)),
                "CREATE_ZIP": str(int(create_zip)),
            },
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )

    return run


@pytest.mark.parametrize(
    "filename",
    ("sample.fastq.gz", "sample.fq.gz", "sample.fastq", "sample.fq"),
)
def test_fastqc_outputs_are_renamed(run_wrapper, tmp_path, filename):
    result = run_wrapper(filename)

    assert result.returncode == 0
    args = (tmp_path / "fastqc.args").read_text().rstrip("\0").split("\0")
    assert args == ["--outdir", f"{tmp_path / 'output'}/", f"/reads/{filename}"]
    assert (tmp_path / "output" / "report.html").read_text() == "html\n"
    assert (tmp_path / "output" / "report.zip").read_text() == "zip\n"
    assert not (tmp_path / "output" / "sample_fastqc.html").exists()
    assert not (tmp_path / "output" / "sample_fastqc.zip").exists()
    assert (tmp_path / "fastqc.log").read_text().splitlines() == [
        "fastqc stdout",
        "fastqc stderr",
    ]


@pytest.mark.parametrize(
    ("html_name", "zip_name"),
    [
        ("sample_fastqc.html", "sample_fastqc.zip"),
        ("report.html", "sample_fastqc.zip"),
        ("sample_fastqc.html", "report.zip"),
    ],
    ids=("neither", "html-only", "zip-only"),
)
def test_only_differently_named_outputs_are_renamed(
    run_wrapper, tmp_path, html_name, zip_name
):
    result = run_wrapper(html_name=html_name, zip_name=zip_name)

    assert result.returncode == 0
    assert (tmp_path / "output" / html_name).read_text() == "html\n"
    assert (tmp_path / "output" / zip_name).read_text() == "zip\n"


def test_fastqc_failure_is_propagated_without_renaming(run_wrapper, tmp_path):
    result = run_wrapper(
        html_name="sample_fastqc.html",
        zip_name="sample_fastqc.zip",
        fastqc_exit=17,
    )

    assert result.returncode == 17
    assert not (tmp_path / "output" / "sample_fastqc.html").exists()
    assert not (tmp_path / "output" / "sample_fastqc.zip").exists()
    assert "fastqc stderr" in (tmp_path / "fastqc.log").read_text()


def test_failed_rename_is_not_hidden_by_unchanged_zip(run_wrapper, tmp_path):
    result = run_wrapper(zip_name="sample_fastqc.zip", create_html=False)

    assert result.returncode != 0
    assert not (tmp_path / "output" / "report.html").exists()
