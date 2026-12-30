""" test identify_impurity_wrapper.sh (mind the .sh suffix) wrapper script """
import subprocess
from pathlib import Path

import pytest


SCRIPT_PATH = (
    Path(__file__).resolve().parents[3]
    / "workflow"
    / "scripts"
    / "identify_impurity_wrapper.sh"
)
SAMPLE = "sample1"
R1 = "sample_R1.fastq.gz"
R2 = "sample_R2.fastq.gz"
DATABASE = "/reference/kraken"


@pytest.fixture
def run_wrapper(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for tool in ("kraken2", "bracken"):
        executable = bin_dir / tool
        executable.write_text(
            "#!/bin/bash\n"
            f"printf '%s\\n' '{tool}' >> \"$FAKE_TOOL_DIR/calls\"\n"
            f'printf \'%s\\0\' "$@" > "$FAKE_TOOL_DIR/{tool}.args"\n'
            f"printf '%s\\n' '{tool} stdout'\n"
            f"printf '%s\\n' '{tool} stderr' >&2\n"
            f'exit "${tool.upper()}_EXIT"\n',
            encoding="utf-8",
        )
        executable.chmod(0o755)

    def run(database=DATABASE, *, kraken_exit=0, bracken_exit=0):
        return subprocess.run(
            [
                "/bin/bash",
                str(SCRIPT_PATH),
                SAMPLE,
                R1,
                R2,
                database,
                str(tmp_path / "kraken.report"),
                str(tmp_path / "bracken.report"),
                "4",
                str(tmp_path / "trigger.txt"),
                str(tmp_path / "tools.log"),
            ],
            env={
                "PATH": str(bin_dir),
                "FAKE_TOOL_DIR": str(tmp_path),
                "KRAKEN2_EXIT": str(kraken_exit),
                "BRACKEN_EXIT": str(bracken_exit),
            },
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )

    return run


@pytest.mark.parametrize("database", ("", "None"), ids=("empty", "none"))
def test_missing_database_skips_both_tools(run_wrapper, tmp_path, database):
    result = run_wrapper(database)

    assert result.returncode == 0
    assert (tmp_path / "trigger.txt").read_text() == (
        f"kraken2 and bracken impurity analysis of {SAMPLE}: SKIPPED\n"
    )
    assert not (tmp_path / "calls").exists()


def test_tools_receive_expected_arguments_and_write_done(run_wrapper, tmp_path):
    result = run_wrapper()

    assert result.returncode == 0
    assert (tmp_path / "calls").read_text().splitlines() == ["kraken2", "bracken"]
    kraken_args = (tmp_path / "kraken2.args").read_text().rstrip("\0").split("\0")
    assert kraken_args == [
        "--db",
        DATABASE,
        "--threads",
        "4",
        "--report",
        str(tmp_path / "kraken.report"),
        "--gzip-compressed",
        "--paired",
        "--output",
        "-",
        R1,
        R2,
    ]
    bracken_args = (tmp_path / "bracken.args").read_text().rstrip("\0").split("\0")
    assert bracken_args == [
        "-d",
        DATABASE,
        "-i",
        str(tmp_path / "kraken.report"),
        "-o",
        str(tmp_path / "bracken.report"),
        "-r",
        "150",
        "-l",
        "S",
        "-t",
        "0",
    ]
    assert (tmp_path / "trigger.txt").read_text() == (
        f"kraken2 and bracken impurity analysis of {SAMPLE} [on {DATABASE}]: DONE\n"
    )
    assert (tmp_path / "tools.log").read_text().splitlines() == [
        "kraken2 stdout",
        "kraken2 stderr",
        "bracken stdout",
        "bracken stderr",
    ]


@pytest.mark.parametrize(
    ("kraken_exit", "bracken_exit", "expected_calls", "expected_exit"),
    [
        (13, 0, ["kraken2"], 13),
        (0, 17, ["kraken2", "bracken"], 17),
    ],
    ids=("kraken-fails", "bracken-fails"),
)
def test_tool_failure_stops_without_writing_done(
    run_wrapper, tmp_path, kraken_exit, bracken_exit, expected_calls, expected_exit
):
    result = run_wrapper(kraken_exit=kraken_exit, bracken_exit=bracken_exit)

    assert result.returncode == expected_exit
    assert (tmp_path / "calls").read_text().splitlines() == expected_calls
    assert not (tmp_path / "trigger.txt").exists()
