import importlib
import sys
from pathlib import Path
from unittest.mock import Mock

import pyBigWig
import pytest
import yaml
from scipy import stats


SCRIPT_DIR = Path(__file__).resolve().parents[3] / "workflow" / "scripts"


@pytest.fixture
def script(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPT_DIR))
    return importlib.import_module("curve_fitting")


@pytest.fixture
def make_bigwig(tmp_path):
    def create(values):
        path = tmp_path / "coverage.bw"
        with pyBigWig.open(str(path), "w") as bigwig:
            bigwig.addHeader([("chr1", 3)])
            for position, value in values:
                bigwig.addEntries(
                    ["chr1"], [position], ends=[position + 1], values=[value]
                )
        return str(path)

    return create


def test_count_coverage_rounds_complete_bigwig(script, make_bigwig):
    path = make_bigwig([(0, 0.6), (1, 1.4), (2, 2.5)])

    assert script.count_coverage_per_base(path) == {1: 2, 2: 1}


@pytest.mark.parametrize(
    "values",
    [
        pytest.param([(0, 1.0), (2, 2.0)], id="missing-position"),
        pytest.param([], id="empty-bigwig"),
    ],
)
def test_count_coverage_rejects_missing_bigwig_values(script, make_bigwig, values):
    path = make_bigwig(values)

    with pytest.raises(ValueError, match="missing or non-finite.*chr1"):
        script.count_coverage_per_base(path)


def test_count_coverage_closes_empty_bigwig(script, monkeypatch):
    bigwig = Mock()
    bigwig.chroms.return_value = {}
    monkeypatch.setattr(script.pyBigWig, "open", lambda path: bigwig)

    with pytest.raises(script.InsufficientDataPoints, match="No coverage observations"):
        script.count_coverage_per_base("empty.bw")
    bigwig.close.assert_called_once()


@pytest.mark.parametrize("value", [float("nan"), float("inf"), float("-inf")])
def test_count_coverage_closes_bigwig_on_non_finite_values(script, monkeypatch, value):
    bigwig = Mock()
    bigwig.chroms.return_value = {"chr1": 1}
    bigwig.values.return_value = [value]
    monkeypatch.setattr(script.pyBigWig, "open", lambda path: bigwig)

    with pytest.raises(ValueError, match="chr1"):
        script.count_coverage_per_base("missing.bw")
    bigwig.close.assert_called_once()


@pytest.mark.parametrize(
    ("counts", "data_type"),
    [
        pytest.param({}, "coverage", id="empty-coverage"),
        pytest.param({0: 2, 2: 1}, "coverage", id="filtered-coverage"),
        pytest.param({}, "score", id="empty-score"),
        pytest.param({0: 2, 4: 1}, "score", id="filtered-score"),
        pytest.param({10: 0}, "score", id="zero-count"),
    ],
)
def test_determine_highest_peak_rejects_no_usable_observations(
    script, counts, data_type
):
    with pytest.raises(
        script.InsufficientDataPoints, match=f"No usable {data_type} observations"
    ):
        script.determine_highest_peak(counts, data_type)


def test_delimiting_rejects_no_positive_counts_below_peak(script):
    with pytest.raises(
        script.InsufficientDataPoints, match="No positive observations at or below peak"
    ):
        script.make_delimited_dataframe({0: 2, 10: 1}, script.HighestPeak(5, 1))


def test_main_rejects_nan_probability_before_reading_input(
    script, monkeypatch, capsys, tmp_path
):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "curve_fitting.py",
            "-v",
            str(tmp_path / "input.vcf"),
            "-b",
            str(tmp_path / "input.bw"),
            "-o",
            str(tmp_path / "output.yaml"),
            "--plot_cov",
            str(tmp_path / "cov.html"),
            "--plot_qual",
            str(tmp_path / "qual.html"),
            "--p_values",
            "nan",
        ],
    )

    with pytest.raises(SystemExit) as exc_info:
        script.main()

    assert exc_info.value.code == 2
    assert "strictly between 0 and 1" in capsys.readouterr().err


def test_main_uses_score_counts_for_score_plot(script, monkeypatch, tmp_path):
    coverage_counts = {10: 3, 11: 4}
    score_counts = {30: 5, 31: 6}
    filtered_coverage = {10: 3}
    filtered_score = {30: 5}
    plots = []
    fit = script.BestFit("normal", 0.0, stats.norm, (10, 1), 1.0)

    monkeypatch.setattr(script, "count_coverage_per_base", lambda path: coverage_counts)
    monkeypatch.setattr(script, "count_variant_scores", lambda path: score_counts)
    monkeypatch.setattr(
        script, "determine_highest_peak", lambda counts, data_type: counts
    )
    monkeypatch.setattr(
        script,
        "make_delimited_dataframe",
        lambda counts, peak: filtered_coverage
        if counts is coverage_counts
        else filtered_score,
    )
    monkeypatch.setattr(
        script,
        "curve_fitting",
        lambda counts, data_type, min_summated_counts: (fit, [data_type]),
    )
    monkeypatch.setattr(
        script,
        "plot_fitting_results",
        lambda results, counts, filtered, data_type, output_html: plots.append(
            (results, counts, filtered, data_type, output_html)
        ),
    )
    output = tmp_path / "output.yaml"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "curve_fitting.py",
            "-v",
            str(tmp_path / "input.vcf"),
            "-b",
            str(tmp_path / "input.bw"),
            "-o",
            str(output),
            "--plot_cov",
            str(tmp_path / "cov.html"),
            "--plot_qual",
            str(tmp_path / "qual.html"),
            "--p_values",
            "0.5",
        ],
    )

    script.main()

    assert plots == [
        (
            ["coverage"],
            coverage_counts,
            filtered_coverage,
            "coverage",
            tmp_path / "cov.html",
        ),
        (["score"], score_counts, filtered_score, "score", tmp_path / "qual.html"),
    ]
    assert yaml.safe_load(output.read_text()) == {
        "coverage": {"model": "normal", "ppf_table": {0.5: 10}},
        "quality_score": {"model": "normal", "ppf_table": {0.5: 10}},
    }
