import csv
import importlib
import runpy
import sys
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pyBigWig
import pytest
import yaml
from scipy import stats


SCRIPT_DIR = Path(__file__).resolve().parents[3] / "workflow" / "scripts"
COVERAGE_COUNTS = (
    Path(__file__).resolve().parents[2]
    / "fixtures"
    / "curve_fitting"
    / "SRR3883464.coverage_counts.csv"
)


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


@pytest.fixture(scope="module")
def observed_coverage_counts():
    with COVERAGE_COUNTS.open(newline="", encoding="utf-8") as file:
        return {int(row["depth"]): int(row["count"]) for row in csv.DictReader(file)}


@pytest.fixture
def coverage_priors(tmp_path):
    """two different priors to guide peak fitting
    - one matching the expected peak
    - one distant from it (which should trigger no-fit outcome)
    """
    priors = {}
    for name, mean, stdv in (("matching", 60, 13), ("distant", 200, 10)):
        path = tmp_path / f"{name}.yaml"
        path.write_text(
            yaml.safe_dump({"fit": {"model": "norm", "mean": mean, "stdv": stdv}}),
            encoding="utf-8",
        )
        priors[name] = path
    return priors


@pytest.fixture(scope="module")
def cached_coverage_fits():
    return {}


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
        fitter_class = (
            script.CoverageFitter if data_type == "coverage" else script.QualityFitter
        )
        script.determine_highest_peak(
            fitter_class.prepare_peak_counts(counts), data_type
        )


@pytest.mark.parametrize(
    ("fitter_name", "counts", "expected"),
    [
        ("CoverageFitter", {}, {}),
        ("CoverageFitter", {0: 9, 1: 8, 2: 7, 3: 6, 10: 5}, {3: 6, 10: 5}),
        ("QualityFitter", {}, {}),
        ("QualityFitter", {0: 9, 4: 8, 5: 2, 9: 3, 10: 4}, {5: 5, 10: 4}),
    ],
)
def test_prepare_peak_counts_filters_or_bins_without_mutating_input(
    script, fitter_name, counts, expected
):
    original = counts.copy()

    assert getattr(script, fitter_name).prepare_peak_counts(counts) == expected
    assert counts == original


@pytest.mark.parametrize(
    ("fitter_name", "counts", "prepared"),
    [
        ("CoverageFitter", {1: 100, 2: 100, 10: 3}, {10: 3}),
        ("QualityFitter", {1: 100, 10: 2, 12: 3}, {10: 5}),
    ],
)
def test_fitter_prepares_counts_before_peak_detection(
    script, monkeypatch, fitter_name, counts, prepared
):
    fitter = getattr(script, fitter_name)(None, None, 1, 0.85)
    monkeypatch.setattr(fitter, "read_counts", lambda path: counts)
    detection = Mock(return_value=script.HighestPeak(10, 3))
    monkeypatch.setattr(script, "determine_highest_peak", detection)
    delimiting = Mock(return_value=counts)
    monkeypatch.setattr(script, "make_delimited_dataframe", delimiting)
    monkeypatch.setattr(
        fitter,
        "_curve_fitting",
        Mock(return_value=(script.BestFit("normal", 0, stats.norm, (10, 1), 0.9), [])),
    )

    result = fitter.fit(Path("input"))

    detection.assert_called_once_with(
        prepared, fitter.data_type, None, None, allow_no_valley=True
    )
    delimiting.assert_called_once_with(counts, detection.return_value)
    assert result.counts == counts


def test_delimiting_rejects_no_positive_counts_below_peak(script):
    with pytest.raises(
        script.InsufficientDataPoints, match="No positive observations at or below peak"
    ):
        script.make_delimited_dataframe({0: 2, 10: 1}, script.HighestPeak(5, 1))


@pytest.mark.parametrize(
    ("mode", "options", "variant_type", "minimum"),
    [
        ("coverage", [], None, 100_000),
        ("quality", ["--snps"], "snps", 1_000),
        ("quality", ["--indels"], "indels", 1_000),
    ],
)
def test_get_parser_parses_modes(
    script, tmp_path, mode, options, variant_type, minimum
):
    input_path = tmp_path / "input"
    output_path = tmp_path / "output.yaml"

    args = script.get_parser().parse_args(
        [mode, str(input_path), "-o", str(output_path), *options]
    )

    assert args.mode == mode
    assert args.input == input_path
    assert args.output == output_path
    assert args.min_counts == minimum
    assert args.min_qof == 0.85
    if mode == "quality":
        assert args.variant_type == variant_type


def test_main_rejects_nan_probability_before_reading_input(script, capsys, tmp_path):
    with pytest.raises(SystemExit) as exc_info:
        script.main(
            [
                "quality",
                str(tmp_path / "input.vcf"),
                "-o",
                str(tmp_path / "output.yaml"),
                "--p_values",
                "nan",
            ]
        )

    assert exc_info.value.code == 2
    assert "strictly between 0 and 1" in capsys.readouterr().err


def test_main_uses_score_counts_for_score_plot(script, monkeypatch, tmp_path):
    score_counts = {30: 5, 31: 6}
    filtered_score = {30: 5}
    plots = []
    fit = script.BestFit("normal", 0.0, stats.norm, (10, 1), 1.0)
    monkeypatch.setattr(
        script.QualityFitter,
        "fit",
        lambda self, path: script.FittingResult(
            peak=script.HighestPeak(30, 5),
            best_fit=fit,
            models=["score"],
            counts=score_counts,
            filtered_counts=filtered_score,
        ),
    )
    monkeypatch.setattr(
        script,
        "plot_fitting_results",
        lambda results, counts, filtered, data_type, output_html: plots.append(
            (results, counts, filtered, data_type, output_html)
        ),
    )
    output = tmp_path / "output.yaml"
    script.main(
        [
            "quality",
            str(tmp_path / "input.vcf"),
            "-o",
            str(output),
            "--plot",
            str(tmp_path / "qual.html"),
            "--p_values",
            "0.5",
        ]
    )

    assert plots == [
        (["score"], score_counts, filtered_score, "score", tmp_path / "qual.html")
    ]
    assert yaml.safe_load(output.read_text()) == {
        "status": "fit",
        "model": "normal",
        "ppf_table": {0.5: 10},
        "peak": 30,
        "qof": 1.0,
    }


@pytest.mark.parametrize(
    "arguments",
    [
        [],
        [
            "-v",
            "input.vcf",
            "-b",
            "input.bw",
            "-o",
            "output.yaml",
            "--plot_cov",
            "cov.html",
            "--plot_qual",
            "qual.html",
        ],
    ],
)
def test_main_requires_mode_and_rejects_legacy_arguments(script, capsys, arguments):
    with pytest.raises(SystemExit) as exc_info:
        script.main(arguments)

    assert exc_info.value.code == 2
    assert "{coverage,quality}" in capsys.readouterr().err


def test_script_entry_point_passes_arguments(script, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", [script.__file__, "--help"])

    with pytest.raises(SystemExit) as exc_info:
        runpy.run_path(script.__file__, run_name="__main__")

    assert exc_info.value.code == 0
    assert "{coverage,quality}" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("variant_type", "expected"),
    [
        (None, {10: 1, 20: 1, 30: 1, 40: 1, 50: 1, 60: 1, 70: 1}),
        ("snps", {10: 1}),
        ("indels", {20: 1, 30: 1}),
    ],
)
def test_count_variant_scores_filters_normalized_type(
    script, tmp_path, variant_type, expected
):
    vcf = tmp_path / "input.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1\t.\tA\tG\t10\t.\tTYPE=snp\n"
        "chr1\t2\t.\tA\tAT\t20\t.\tTYPE=ins\n"
        "chr1\t3\t.\tAT\tA\t30\t.\tTYPE=del\n"
        "chr1\t4\t.\tA\tG,AT\t40\t.\tTYPE=snp,ins\n"
        "chr1\t5\t.\tAT\tGC\t50\t.\tTYPE=mnp\n"
        "chr1\t6\t.\tA\tG\t60\t.\t.\n"
        "chr1\t7\t.\tA\tG\t70\t.\tNOTTYPE=snp\n"
        "chr1\t8\t.\tA\tG\t.\t.\tTYPE=snp\n"
    )

    assert script.count_variant_scores(vcf, variant_type) == expected


def test_quality_of_fit_uses_centered_conditional_probabilities(script):
    data = [0, 0, 1, 1, 2, 2]
    cdf = stats.norm.cdf([-0.5, 0.5, 1.5, 2.5], loc=1, scale=1)
    probabilities = np.diff(cdf) / (cdf[-1] - cdf[0])
    expected = 1 - np.abs(np.full(3, 1 / 3) - probabilities).sum() / 2

    assert script.calculate_quality_of_fit(stats.norm, data, (1, 1)) == pytest.approx(
        expected
    )


@pytest.mark.parametrize(
    ("fitter_name", "minimum_qof", "expect_student_t"),
    [
        ("CoverageFitter", 0.8, False),
        ("CoverageFitter", 0.86, False),
        ("CoverageFitter", 0.9, True),
        ("QualityFitter", 0.9, False),
    ],
    ids=[
        "below-fit-qof",
        "equal-to-fit-qof",
        "coverage-fallback",
        "quality-no-fallback",
    ],
)
def test_curve_fitting_uses_requested_qof_for_optional_model(
    script, monkeypatch, fitter_name, minimum_qof, expect_student_t
):
    for distribution in (stats.norm, stats.gennorm, stats.hypsecant, stats.t):
        monkeypatch.setattr(distribution, "fit", Mock(return_value=(10.0, 1.0)))
        monkeypatch.setattr(distribution, "logpdf", Mock(return_value=np.zeros(3)))
    monkeypatch.setattr(script, "calculate_quality_of_fit", lambda *args: 0.86)
    fitter = getattr(script, fitter_name)(None, None, 1, minimum_qof)

    _, models = fitter._curve_fitting({9: 1, 10: 1, 11: 1})

    assert ("student_t" in [model[0] for model in models]) is expect_student_t
    assert stats.t.fit.called is expect_student_t


def test_curve_fitting_rejects_empty_initial_distributions(script, monkeypatch):
    monkeypatch.setattr(script.CoverageFitter, "initial_dist_map", {})
    fitter = script.CoverageFitter(None, None, 1, 0.85)

    with pytest.raises(ValueError, match="At least one initial distribution"):
        fitter._curve_fitting({10: 1})


@pytest.mark.parametrize(("count", "accepted"), [(4, False), (5, True), (6, True)])
def test_curve_fitting_uses_configured_minimum_counts(
    script, monkeypatch, count, accepted
):
    monkeypatch.setattr(
        script.CoverageFitter, "initial_dist_map", {"normal": stats.norm}
    )
    monkeypatch.setattr(script.CoverageFitter, "optional_dist_map", {})
    monkeypatch.setattr(stats.norm, "fit", Mock(return_value=(10.0, 1.0)))
    monkeypatch.setattr(stats.norm, "logpdf", Mock(return_value=np.zeros(count)))
    monkeypatch.setattr(script, "calculate_quality_of_fit", lambda *args: 0.9)
    fitter = script.CoverageFitter(None, None, 5, 0.85)

    if not accepted:
        with pytest.raises(script.InsufficientDataPoints, match="Required minimum: 5"):
            fitter._curve_fitting({10: count})
    else:
        best_fit, _ = fitter._curve_fitting({10: count})
        assert best_fit.name == "normal"


def test_peak_detection_allows_no_valley_when_requested(script, monkeypatch):
    def no_valley(data):
        raise script.NoPeakFound("no valley")

    monkeypatch.setattr(script, "get_extrema_threshold", no_valley)
    counts = {8: 1, 9: 2, 10: 3, 11: 2, 12: 1}

    with pytest.raises(script.NoPeakFound):
        script.determine_highest_peak(counts, "coverage")
    assert (
        script.determine_highest_peak(counts, "coverage", allow_no_valley=True).value
        == 10
    )


@pytest.mark.parametrize("data_type", ["coverage", "score"])
def test_peak_detection_does_not_transform_prepared_counts(
    script, monkeypatch, data_type
):
    monkeypatch.setattr(script, "get_extrema_threshold", lambda data: 0)
    counts = {11: 2, 12: 3, 13: 2}

    peak = script.determine_highest_peak(counts, data_type)

    assert (peak.value, peak.count) == (12, 3)


@pytest.mark.parametrize(
    ("peak_value", "accepted"),
    [(8, True), (12, True), (7, False), (13, False)],
)
def test_fitter_applies_prior_bounds_before_fitting(
    script, monkeypatch, peak_value, accepted
):
    prior = script.NormalPrior("norm", 10, 2)
    fitter = script.CoverageFitter(prior, prior.peak_bounds(1, None), 1, 0.85)
    monkeypatch.setattr(fitter, "read_counts", lambda path: {peak_value: 10})
    monkeypatch.setattr(
        script,
        "determine_highest_peak",
        lambda *args, **kwargs: script.HighestPeak(peak_value, 10),
    )
    monkeypatch.setattr(script, "make_delimited_dataframe", lambda counts, peak: counts)
    fitting = Mock(
        return_value=(script.BestFit("normal", 0, stats.norm, (10, 2), 0.9), [])
    )
    monkeypatch.setattr(fitter, "_curve_fitting", fitting)

    result = fitter.fit(Path("input.bw"))

    assert (result.reason is None) is accepted
    assert fitting.call_count == int(accepted)
    if accepted:
        fitting.assert_called_once_with({peak_value: 10})
    if not accepted:
        assert "outside prior bounds" in result.reason


def test_fitter_rejects_low_quality_fit(script, monkeypatch):
    fitter = script.QualityFitter(None, None, 1, 0.85)
    monkeypatch.setattr(fitter, "read_counts", lambda path: {10: 2})
    monkeypatch.setattr(
        script,
        "determine_highest_peak",
        lambda *args, **kwargs: script.HighestPeak(10, 2),
    )
    monkeypatch.setattr(script, "make_delimited_dataframe", lambda counts, peak: counts)
    monkeypatch.setattr(
        fitter,
        "_curve_fitting",
        lambda *args, **kwargs: (
            script.BestFit("normal", 0, stats.norm, (10, 2), 0.8),
            [],
        ),
    )

    result = fitter.fit(Path("input.vcf"))

    assert "Quality of fit" in result.reason
    assert result.best_fit is None


@pytest.mark.parametrize("fitter_name", ["CoverageFitter", "QualityFitter"])
@pytest.mark.parametrize("min_qof", [0.5, 0.95])
def test_fitter_applies_configured_quality_threshold(
    script, monkeypatch, fitter_name, min_qof
):
    fitter = getattr(script, fitter_name)(None, None, 1, min_qof)
    monkeypatch.setattr(fitter, "read_counts", lambda path: {10: 2})
    monkeypatch.setattr(
        script,
        "determine_highest_peak",
        lambda *args, **kwargs: script.HighestPeak(10, 2),
    )
    monkeypatch.setattr(script, "make_delimited_dataframe", lambda counts, peak: counts)
    fitting = Mock(
        return_value=(script.BestFit("normal", 0, stats.norm, (10, 2), 0.9), [])
    )
    monkeypatch.setattr(fitter, "_curve_fitting", fitting)

    result = fitter.fit(Path("input"))

    fitting.assert_called_once_with({10: 2})
    assert (result.best_fit is not None) is (0.9 >= min_qof)


def test_prior_yaml_and_quantile_bounds(script, tmp_path):
    path = tmp_path / "prior.yaml"
    path.write_text("fit:\n  model: norm\n  mean: 100\n  stdv: 10\n")

    prior = script.read_distribution_prior(path)
    lower, upper = prior.peak_bounds(1, (0.4, 0.6))

    assert prior.model == "norm"
    assert lower == pytest.approx(stats.norm.ppf(0.4, loc=100, scale=10))
    assert upper == pytest.approx(stats.norm.ppf(0.6, loc=100, scale=10))


def test_normal_prior_from_yaml(script, tmp_path):
    path = tmp_path / "prior.yaml"
    path.write_text("fit:\n  model: norm\n  mean: 100\n  stdv: 10\n")

    prior = script.NormalPrior.from_prior_yaml_file(path)

    assert isinstance(prior, script.DistributionPrior)
    assert prior.model == "norm"
    assert prior.peak_bounds(1, None) == (90, 110)


def test_normal_prior_rejects_other_models(script):
    with pytest.raises(ValueError, match="model 'norm'"):
        script.NormalPrior("expon", 100, 10)


@pytest.mark.parametrize(
    "content",
    [
        "fit: {model: norm, mean: 1, stdv: 0}",
        "fit: {model: norm, mean: .nan, stdv: 1}",
        "fit: {model: norm, mean: 1}",
        "fit: {model: other, mean: 1, stdv: 1}",
        "fit: null",
    ],
)
def test_prior_yaml_rejects_invalid_fit(script, tmp_path, content):
    path = tmp_path / "prior.yaml"
    path.write_text(content)

    with pytest.raises(ValueError):
        script.read_distribution_prior(path)
    with pytest.raises(ValueError):
        script.NormalPrior.from_prior_yaml_file(path)


def test_quality_cli_fits_normalized_snps(script, tmp_path):
    rng = np.random.default_rng(42)
    values = np.rint(rng.normal(600, 80, size=3000)).astype(int)
    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        + "".join(
            f"chr1\t{index}\t.\tA\tG\t{value}\t.\tTYPE=snp\n"
            for index, value in enumerate(values, 1)
        )
        + "chr1\t3001\t.\tA\tAT\t10\t.\tTYPE=ins\n"
    )
    output = tmp_path / "fit.yaml"

    script.main(
        [
            "quality",
            str(vcf),
            "-o",
            str(output),
            "--snps",
            "--prior-mean",
            "600",
            "--prior-std",
            "80",
            "--min-qof",
            "0.7",
            "--p_values",
            "0.5",
        ]
    )

    result = yaml.safe_load(output.read_text())
    assert result["status"] == "fit"
    assert 520 <= result["peak"] <= 680
    assert result["qof"] >= 0.7
    assert set(result["ppf_table"]) == {0.5}


@pytest.mark.parametrize(
    ("min_counts", "status"),
    [(None, "no_fit"), (1000, "fit")],
    ids=["coverage-default", "cli-override"],
)
def test_coverage_cli_fits_with_prior_file(script, tmp_path, min_counts, status):
    rng = np.random.default_rng(42)
    values = np.rint(rng.normal(80, 8, size=3000)).astype(float).tolist()
    bigwig_path = tmp_path / "input.bw"
    with pyBigWig.open(str(bigwig_path), "w") as bigwig:
        bigwig.addHeader([("chr1", len(values))])
        bigwig.addEntries(
            ["chr1"] * len(values),
            list(range(len(values))),
            ends=list(range(1, len(values) + 1)),
            values=values,
        )
    prior = tmp_path / "prior.yaml"
    prior.write_text("fit:\n  model: norm\n  mean: 80\n  stdv: 8\n")
    output = tmp_path / "fit.yaml"

    arguments = [
        "coverage",
        str(bigwig_path),
        "-o",
        str(output),
        "--prior",
        str(prior),
        "--p_values",
        "0.5",
    ]
    if min_counts is not None:
        arguments.extend(["--min-counts", str(min_counts)])
    script.main(arguments)

    result = yaml.safe_load(output.read_text())
    assert result["status"] == status
    if status == "fit":
        assert 72 <= result["peak"] <= 88
        assert 70 <= result["ppf_table"][0.5] <= 90
    else:
        assert "Required minimum: 100000" in result["reason"]
        assert "ppf_table" not in result


@pytest.mark.parametrize(
    ("prior_name", "options", "outcome", "message"),
    [
        # Without a prior, the observed peak fits when the QoF requirement is modest.
        pytest.param(None, ["--min-qof", "0.9"], "fit", None, id="no-prior"),
        # A normal prior centered on the observed distribution permits the fit.
        pytest.param("matching", ["--min-qof", "0.9"], "fit", None, id="matching-file"),
        # A distant prior rejects the peak and writes a no-fit result, not thresholds.
        pytest.param(
            "distant", [], "no_fit", "outside prior bounds", id="distant-file"
        ),
        # Equivalent explicit mean and standard deviation also permit the fit.
        pytest.param(
            None,
            ["--prior-mean", "60", "--prior-std", "13", "--min-qof", "0.9"],
            "fit",
            None,
            id="matching-parameters",
        ),
        # The peak is outside one standard deviation of this shifted prior.
        pytest.param(
            None,
            ["--prior-mean", "75", "--prior-std", "10", "--prior-sd", "1"],
            "no_fit",
            "outside prior bounds",
            id="narrow-sd",
        ),
        # Widening the same prior to two standard deviations includes the peak.
        pytest.param(
            None,
            ["--prior-mean", "75", "--prior-std", "10", "--prior-sd", "2"],
            "fit",
            None,
            id="wide-sd",
        ),
        # The matching prior's central 40th-60th percentile interval includes the peak.
        pytest.param(
            "matching",
            ["--prior-quantiles", "0.4", "0.6"],
            "fit",
            None,
            id="matching-quantiles",
        ),
        # The central 40th-60th percentiles of a shifted prior exclude the peak.
        pytest.param(
            None,
            [
                "--prior-mean",
                "70",
                "--prior-std",
                "13",
                "--prior-quantiles",
                "0.4",
                "0.6",
            ],
            "no_fit",
            "outside prior bounds",
            id="narrow-quantiles",
        ),
        # The shifted prior's wider 10th-90th percentile interval includes the peak.
        pytest.param(
            None,
            [
                "--prior-mean",
                "70",
                "--prior-std",
                "13",
                "--prior-quantiles",
                "0.1",
                "0.9",
            ],
            "fit",
            None,
            id="wide-quantiles",
        ),
        # A QoF requirement above the observed fit rejects it despite a matching prior.
        pytest.param(
            "matching",
            ["--min-qof", "0.99"],
            "no_fit",
            "Quality of fit",
            id="strict-qof",
        ),
        # A rejected prior takes precedence over the stricter QoF requirement.
        pytest.param(
            "distant",
            ["--min-qof", "0.99"],
            "no_fit",
            "outside prior bounds",
            id="prior-first",
        ),
        # Supplying a file and explicit parameters together is an argument error.
        pytest.param(
            "matching",
            ["--prior-mean", "60", "--prior-std", "13"],
            "argument_error",
            "--prior cannot be combined",
            id="conflicting-priors",
        ),
        # Reversed quantile bounds are rejected before creating output.
        pytest.param(
            "matching",
            ["--prior-quantiles", "0.6", "0.4"],
            "argument_error",
            "--prior-quantiles must satisfy",
            id="invalid-quantiles",
        ),
        # A standard-deviation bound without a prior is invalid.
        pytest.param(
            None,
            ["--prior-sd", "1"],
            "argument_error",
            "prior bounds require",
            id="bounds-without-prior",
        ),
        # A non-positive standard-deviation multiplier is rejected.
        pytest.param(
            "matching",
            ["--prior-sd", "0"],
            "argument_error",
            "--prior-sd must be finite and positive",
            id="invalid-sd-bound",
        ),
        # A prior mean cannot be supplied without its standard deviation.
        pytest.param(
            None,
            ["--prior-mean", "60"],
            "argument_error",
            "--prior-mean and --prior-std must be supplied together",
            id="missing-prior-std",
        ),
        # A non-positive standard deviation raises rather than writing a result.
        pytest.param(
            None,
            ["--prior-mean", "60", "--prior-std", "0"],
            "value_error",
            "standard deviation must be finite and positive",
            id="invalid-prior-std",
        ),
        # QoF values above one are invalid and cannot produce an output file.
        pytest.param(
            None,
            ["--min-qof", "1.01"],
            "argument_error",
            "--min-qof must be between 0 and 1",
            id="invalid-qof",
        ),
    ],
)
def test_coverage_fixture_cli_prior_and_quality_guards(
    script,
    monkeypatch,
    tmp_path,
    capsys,
    observed_coverage_counts,
    coverage_priors,
    cached_coverage_fits,
    prior_name,
    options,
    outcome,
    message,
):
    monkeypatch.setattr(
        script.CoverageFitter,
        "read_counts",
        lambda self, path: observed_coverage_counts,
    )
    monkeypatch.setattr(script.CoverageFitter, "optional_dist_map", {})
    real_curve_fitting = script.CoverageFitter._curve_fitting

    def reuse_coverage_fit(self, counts):
        key = (
            tuple(counts.items()),
            self.data_type,
            self.min_counts,
            self.min_qof,
            tuple(self.initial_dist_map.items()),
            tuple(self.optional_dist_map.items()),
        )
        if key not in cached_coverage_fits:
            cached_coverage_fits[key] = real_curve_fitting(self, counts)
        return cached_coverage_fits[key]

    # Fit the unchanged, multimillion-observation histogram once for all cases.
    monkeypatch.setattr(script.CoverageFitter, "_curve_fitting", reuse_coverage_fit)
    output = tmp_path / "fit.yaml"
    arguments = ["coverage", "fixture.bw", "-o", str(output), "--p_values", "0.5"]
    if prior_name is not None:
        arguments.extend(["--prior", str(coverage_priors[prior_name])])
    arguments.extend(options)

    if outcome == "argument_error":
        with pytest.raises(SystemExit) as exc_info:
            script.main(arguments)
        assert exc_info.value.code == 2
        assert message in capsys.readouterr().err
        assert not output.exists()
        return
    if outcome == "value_error":
        with pytest.raises(ValueError, match=message):
            script.main(arguments)
        assert not output.exists()
        return

    script.main(arguments)

    result = yaml.safe_load(output.read_text(encoding="utf-8"))
    assert result["status"] == outcome
    if outcome == "no_fit":
        assert message in result["reason"]
        assert "ppf_table" not in result
    else:
        assert result["peak"] == 61
        assert result["qof"] >= 0.9
        assert set(result["ppf_table"]) == {0.5}


@pytest.mark.parametrize("mode", ["coverage", "quality"])
@pytest.mark.parametrize(
    ("options", "expected"), [([], 4321), (["--min-counts", "7"], 7)]
)
def test_cli_passes_fitter_default_or_override(
    script, monkeypatch, tmp_path, mode, options, expected
):
    fitter_class = script.CoverageFitter if mode == "coverage" else script.QualityFitter
    monkeypatch.setattr(fitter_class, "minimum_required_observations", 4321)
    monkeypatch.setattr(
        fitter_class,
        "fit",
        lambda self, path: script.FittingResult(reason=str(self.min_counts)),
    )
    output = tmp_path / "fit.yaml"

    script.main([mode, "input", "-o", str(output), *options])

    assert yaml.safe_load(output.read_text())["reason"] == str(expected)


@pytest.mark.parametrize("mode", ["coverage", "quality"])
@pytest.mark.parametrize(
    ("options", "expected"), [([], 0.42), (["--min-qof", "0.9"], 0.9)]
)
def test_cli_passes_fitter_qof_default_or_override(
    script, monkeypatch, tmp_path, mode, options, expected
):
    fitter_class = script.CoverageFitter if mode == "coverage" else script.QualityFitter
    monkeypatch.setattr(fitter_class, "minimum_quality_of_fit", 0.42)
    monkeypatch.setattr(
        fitter_class,
        "fit",
        lambda self, path: script.FittingResult(reason=str(self.min_qof)),
    )
    output = tmp_path / "fit.yaml"

    script.main([mode, "input", "-o", str(output), *options])

    assert yaml.safe_load(output.read_text())["reason"] == str(expected)


def test_coverage_cli_rejects_peak_outside_prior(script, tmp_path):
    bigwig_path = tmp_path / "input.bw"
    with pyBigWig.open(str(bigwig_path), "w") as bigwig:
        bigwig.addHeader([("chr1", 3)])
        bigwig.addEntries(["chr1"], [0], ends=[3], values=[80.0])
    output = tmp_path / "fit.yaml"

    script.main(
        [
            "coverage",
            str(bigwig_path),
            "-o",
            str(output),
            "--prior-mean",
            "100",
            "--prior-std",
            "5",
        ]
    )

    result = yaml.safe_load(output.read_text())
    assert result["status"] == "no_fit"
    assert "outside prior bounds" in result["reason"]
    assert "ppf_table" not in result


def test_cli_no_fit_does_not_report_thresholds(script, monkeypatch, tmp_path):
    monkeypatch.setattr(
        script.QualityFitter,
        "fit",
        lambda self, path: script.FittingResult(reason="Peak outside prior bounds"),
    )
    output = tmp_path / "fit.yaml"

    script.main(["quality", "missing.vcf", "-o", str(output)])

    assert yaml.safe_load(output.read_text()) == {
        "status": "no_fit",
        "reason": "Peak outside prior bounds",
    }


@pytest.mark.parametrize(
    "options",
    [
        ["--prior-mean", "10"],
        ["--prior-sd", "1"],
        ["--prior-mean", "10", "--prior-std", "2", "--prior-quantiles", "0.6", "0.4"],
        ["--min-qof", "nan"],
        ["--min-counts", "0"],
        ["--snps", "--indels"],
    ],
)
def test_quality_cli_rejects_invalid_options(script, tmp_path, options):
    with pytest.raises(SystemExit) as exc_info:
        script.main(
            ["quality", "input.vcf", "-o", str(tmp_path / "out.yaml"), *options]
        )

    assert exc_info.value.code == 2
