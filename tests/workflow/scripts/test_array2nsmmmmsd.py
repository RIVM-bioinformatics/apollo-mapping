import io
import math
import runpy
import sys
from pathlib import Path

import pytest


SCRIPT_PATH = (
    Path(__file__).resolve().parents[3] / "workflow" / "scripts" / "array2nsmmmmsd.py"
)


def run_main(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    input_values: str,
    *arguments: str,
) -> str:
    monkeypatch.setattr(sys, "stdin", io.StringIO(input_values))
    monkeypatch.setattr(sys, "argv", ["array2nsmmmmsd.py", *arguments])

    with pytest.raises(SystemExit) as exit_info:
        runpy.run_path(str(SCRIPT_PATH), run_name="__main__")

    assert exit_info.value.code == 0
    return capsys.readouterr().out


def parse_statistics(output: str) -> dict[str, str | float]:
    lines = output.splitlines()
    if lines[0] == "fit:":
        lines = lines[1:]

    statistics: dict[str, str | float] = {}
    for line in lines:
        key, value = line.strip().split(": ", maxsplit=1)
        statistics[key] = value if key == "model" else float(value)
    return statistics


@pytest.mark.parametrize(
    ("input_values", "expected"),
    [
        pytest.param(
            "-2\n0\n2\n2\n",
            {
                "n": 4,
                "sum": 2,
                "min": -2,
                "max": 2,
                "median": 1,
                "mean": 0.5,
                "stdv": 1.915,
            },
            id="integers-with-negative-zero-and-duplicate-values",
        ),
        pytest.param(
            "1.25\n2.50\n",
            {
                "n": 2,
                "sum": 3.8,
                "min": 1.25,
                "max": 2.5,
                "median": 1.875,
                "mean": 1.88,
                "stdv": 0.88,
            },
            id="decimal-values",
        ),
        pytest.param(
            "1e-05\n2e-05\n",
            {
                "n": 2,
                "sum": 3e-05,
                "min": 1e-05,
                "max": 2e-05,
                "median": 1.5e-05,
                "mean": 1.5e-05,
                "stdv": 7e-06,
            },
            id="scientific-notation",
        ),
    ],
)
def test_main_reports_statistics(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    input_values: str,
    expected: dict[str, float],
) -> None:
    output = run_main(monkeypatch, capsys, input_values)
    statistics = parse_statistics(output)

    assert statistics["model"] == "norm"
    assert {key: value for key, value in statistics.items() if key != "model"} == (
        pytest.approx(expected)
    )


def test_main_reports_nan_standard_deviation_for_single_value(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    output = run_main(monkeypatch, capsys, "7\n")
    statistics = parse_statistics(output)

    assert statistics["n"] == 1
    assert statistics["sum"] == pytest.approx(7)
    assert statistics["mean"] == pytest.approx(7)
    assert math.isnan(statistics["stdv"])


def test_main_indents_output_when_requested(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    output = run_main(monkeypatch, capsys, "1\n2\n", "--indented")

    assert output.startswith("fit:\n  model: norm\n")
    assert all(line.startswith("  ") for line in output.splitlines()[1:])
    assert parse_statistics(output)["n"] == 2
