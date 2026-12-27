"""The figure script picks the same bins as `fit_scores_with_reference` in src/rust/evalue.rs."""

import math

import matplotlib.pyplot as plt

from plot_fit_scores_tests import (
    PLOTTERS,
    plot_full_bins_test,
    plot_too_few_bins_test,
    ratio_baseline,
    usable_bins,
)


def test_usable_bins_skip_the_peak_and_small_bins():
    bins = [[12, 100], [13, 60], [14, 40], [15, 31], [16, 29]]
    assert usable_bins(bins, [], 30) == [(13, 60, None), (14, 40, None), (15, 31, None)]


def test_usable_bins_start_after_the_last_of_tied_peaks():
    # tail_bins in evalue.rs uses Iterator::max_by_key, which returns the last of tied bins.
    bins = [[12, 100], [13, 100], [14, 60], [15, 40]]
    assert usable_bins(bins, [], 30) == [(14, 60, None), (15, 40, None)]


def test_usable_bins_need_the_reference_bin_too():
    bins = [[12, 100], [13, 60], [14, 40], [15, 31]]
    reference = [[12, 100], [13, 45], [14, 29]]
    assert usable_bins(bins, reference, 30) == [(13, 60, 45)]


def test_ratio_baseline_of_a_constant_ratio_is_flat():
    usable = [(s, 150 * 2**-s, 100 * 2**-s) for s in range(13, 25)]
    slope, intercept = ratio_baseline(usable, 8)
    assert abs(slope) < 1e-12
    assert abs(intercept - math.log(1.5)) < 1e-12


def test_every_test_has_a_plotter():
    assert sorted(PLOTTERS) == [
        "fit_scores_needs_enough_bins",
        "fit_scores_recovers_slope_and_stops_at_homolog_excess",
        "fit_scores_with_reference_stops_where_the_ratio_rises",
        "fits_refuse_a_rising_curve",
        "short_fit_warning_counts_full_bins",
        "survival_and_bin_counts",
    ]


def test_full_bins_figure_draws_fitted_and_left_out_bins():
    fit = {"score_lo": 13, "score_hi": 16, "lambda": 0.4, "ln_intercept": 9.3}
    bins = [[12, 100], [13, 60], [14, 40], [15, 20], [16, 31]]
    case = {"label": "fitted to 3 bins", "bins": bins, "fit": fit}
    with plt.rc_context():
        fig = plot_full_bins_test({"min_bin_count": 30, "cases": [case, case]})
    drawn = {line.get_label(): line.get_xydata().tolist() for line in fig.axes[1].lines}
    assert drawn["bins the line is fitted to"] == [[13, 60], [14, 40], [16, 31]]
    assert drawn["bins it leaves out"] == [[12, 100], [15, 20]]
    assert fig.axes[1].get_title() == "line from bin 13 to bin 16, fitted to 3 bins"
    plt.close(fig)


def test_too_few_bins_figure_draws_every_nonempty_bin():
    record = {
        "min_bin_count": 30,
        "cases": [
            {
                "label": "three usable bins",
                "bins": [[12, 100], [13, 60], [14, 40], [15, 31]],
                "reference_bins": [],
                "made_with_lambda": None,
                "fit": None,
            }
        ],
    }
    fig = plot_too_few_bins_test(record)
    points = [
        line.get_xydata()[0].tolist() for line in fig.axes[0].lines if line.get_marker() == "o"
    ]
    assert points == [[12, 100], [13, 60], [14, 40], [15, 31]]
    plt.close(fig)
