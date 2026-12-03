import argparse
import ast
import importlib.util
import math
import runpy
import sys
from pathlib import Path

import numpy as np
import pytest
import yaml


SCRIPT_PATH = (
    Path(__file__).resolve().parents[3]
    / "workflow"
    / "scripts"
    / "generate_ppf_table.py"
)
PROBABILITIES = (0.8413447460685429, 0.5, 0.5)


@pytest.fixture
def script():
    spec = importlib.util.spec_from_file_location("generate_ppf_table", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize(
    "make_values",
    [list, tuple, np.array, iter],
    ids=["list", "tuple", "array", "iterator"],
)
def test_generate_ppf_table_accepts_iterables(script, make_values):
    values = make_values(PROBABILITIES)

    result = script.generate_ppf_table("norm", (0, 1), values)

    assert result.columns.tolist() == ["p", "threshold"]
    assert result["p"].tolist() == list(PROBABILITIES)
    assert result["threshold"].tolist() == pytest.approx([1, 0, 0])


@pytest.mark.parametrize(
    ("model_name", "params", "expected"),
    [
        pytest.param("uniform", (2, 4), [3, 4, 5], id="uniform"),
        pytest.param(
            "expon",
            (2, 3),
            [2 + 3 * math.log(4 / 3), 2 + 3 * math.log(2), 2 + 3 * math.log(4)],
            id="exponential",
        ),
        pytest.param(
            "logistic",
            (2, 3),
            [2 - 3 * math.log(3), 2, 2 + 3 * math.log(3)],
            id="logistic",
        ),
    ],
)
def test_generate_ppf_table_two_parameter_distributions(
    script, model_name, params, expected
):
    probabilities = (0.25, 0.5, 0.75)

    result = script.generate_ppf_table(model_name, params, probabilities)

    assert result["p"].tolist() == list(probabilities)
    assert result["threshold"].tolist() == pytest.approx(expected)


@pytest.mark.parametrize(
    "make_empty",
    [
        pytest.param(lambda: None, id="none"),
        pytest.param(list, id="list"),
        pytest.param(tuple, id="tuple"),
        pytest.param(lambda: np.array([]), id="array"),
        pytest.param(lambda: iter(()), id="iterator"),
    ],
)
def test_empty_probabilities_use_defaults(script, make_empty):
    expected = script.generate_ppf_table("norm", (0, 1))

    result = script.generate_ppf_table("norm", (0, 1), make_empty())

    assert result.equals(expected)
    assert len(result) == 18


@pytest.mark.parametrize(
    ("digits", "expected"),
    [(None, 1.86), (0, 2), (1, 1.9), (2, 1.86)],
)
def test_generate_ppf_table_rounding(script, digits, expected):
    result = script.generate_ppf_table("norm", (1.86, 1), [0.5], digits)

    assert result["threshold"].tolist() == pytest.approx([expected])
    if digits == 0:
        assert result["threshold"].dtype.kind in "iu"


def test_generate_ppf_table_rejects_unknown_model(script):
    with pytest.raises(AttributeError, match="missing_model"):
        script.generate_ppf_table("missing_model", (0, 1), [0.5])


def test_parse_p_values_accepts_whitespace_and_duplicates(script):
    assert script.parse_p_values(" 0.25, 0.5, 0.25 ") == [0.25, 0.5, 0.25]


@pytest.mark.parametrize(
    "values",
    ["0", "1", "-0.1", "1.1", "nan", "0.5,nan", "inf", "-inf"],
)
def test_parse_p_values_rejects_non_probabilities(script, values):
    with pytest.raises(argparse.ArgumentTypeError, match="strictly between 0 and 1"):
        script.parse_p_values(values)


@pytest.mark.parametrize("values", ["", " ", "word", "0.5,", ",0.5"])
def test_parse_p_values_rejects_malformed_input(script, values):
    with pytest.raises(argparse.ArgumentTypeError, match="numerical values"):
        script.parse_p_values(values)


@pytest.mark.parametrize("style", ["tsv", "csv", "yaml", "dict"])
def test_cli_output_formats(monkeypatch, capsys, style):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            str(SCRIPT_PATH),
            "norm",
            "10.2",
            "1.14",
            "--p_values",
            "0.5",
            "--outstyle",
            style,
            "--round",
            "2",
        ],
    )

    runpy.run_path(str(SCRIPT_PATH), run_name="__main__")

    output = capsys.readouterr().out
    if style == "yaml":
        assert yaml.safe_load(output) == {"ppf_table": {0.5: 10.2}}
    elif style == "dict":
        assert ast.literal_eval(output) == {0.5: 10.2}
    else:
        separator = "\t" if style == "tsv" else ","
        assert output == f"p{separator}threshold\n0.5{separator}10.2\n"


def test_cli_rejects_accepted_but_unimplemented_format(monkeypatch, capsys, script):
    parser = script.get_parser()
    outstyle = parser._option_string_actions["--outstyle"]
    monkeypatch.setattr(outstyle, "choices", [*outstyle.choices, "future"])
    monkeypatch.setattr(script, "get_parser", lambda: parser)
    monkeypatch.setattr(
        sys, "argv", [str(SCRIPT_PATH), "norm", "0", "1", "--outstyle", "future"]
    )

    with pytest.raises(ValueError, match=r"outstyle: 'future' is not supported\."):
        script.main()

    assert capsys.readouterr().out == ""


@pytest.mark.parametrize(
    "arguments",
    [
        pytest.param([], id="missing-arguments"),
        pytest.param(["norm", "0", "1", "--p_values", "nan"], id="nan"),
        pytest.param(["norm", "0", "1", "--outstyle", "json"], id="unknown-format"),
        pytest.param(["norm", "0", "1", "--round", "6"], id="invalid-rounding"),
    ],
)
def test_cli_rejects_invalid_arguments(monkeypatch, capsys, arguments):
    monkeypatch.setattr(sys, "argv", [str(SCRIPT_PATH), *arguments])

    with pytest.raises(SystemExit) as exit_info:
        runpy.run_path(str(SCRIPT_PATH), run_name="__main__")

    assert exit_info.value.code == 2
    assert "error:" in capsys.readouterr().err
