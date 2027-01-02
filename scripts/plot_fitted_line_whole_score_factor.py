"""Draw why a fitted line's E-value needs no correction for whole-number scores.

Calculates expected counts of chance regions; no search and no random numbers. The same
numbers are held by `test_fitted_line_already_holds_the_whole_score_factor` in
src/rust/evalue.rs, which uses kmerseek's own line fit.

    python scripts/plot_fitted_line_whole_score_factor.py docs/images/fitted_line_whole_score_factor
"""

import sys
from math import ceil, exp, floor, log

import numpy as np
import pubfig as pf

PENALTY = 2.0
BIN_WIDTH = 0.5
MIN_BIN_COUNT = 30
FIT_BINS = 8
STARTS = 1e9  # K x query residues x database residues
ALPHABETS = {"hp_lehninger2": 0.507572, "gbmr4": 0.403180}
WAYS = ["Exact K", "Fitted line", "Fitted line × factor"]
COLORS = dict(zip(WAYS, ["#0072B2", "#009E73", "#D55E00"]))
MARKERS = dict(zip(WAYS, ["o", "s", "^"]))


def solve_lambda(u):
    """Positive root of u e^x + (1 - u) e^(-PENALTY x) = 1."""
    low, high = 1e-9, 60.0
    for _ in range(200):
        mid = (low + high) / 2
        if u * exp(mid) + (1 - u) * exp(-PENALTY * mid) < 1:
            low = mid
        else:
            high = mid
    return low


def fit_line(lambdas):
    """(K x residues, r_database) of the line through the last bins with enough regions."""
    bins = {}
    for lam in lambdas:
        for score in range(100):
            b = floor(lam * score / BIN_WIDTH)
            n = STARTS / len(lambdas) * exp(-lam * score) * (1 - exp(-lam))
            bins[b] = bins.get(b, 0) + n
    used = [(b, log(round(n))) for b, n in sorted(bins.items()) if round(n) >= MIN_BIN_COUNT]
    x, y = np.array(used[-FIT_BINS:]).T
    slope, intercept = np.polyfit(x, y, 1)
    return exp(intercept) / (1 - exp(slope)), -slope / BIN_WIDTH


def found_over_promised(lambdas, k_mn, r, cutoff):
    """Regions with k_mn e^(-r lambda S) <= cutoff, S a whole number, over the cutoff."""
    lowest = [ceil(log(k_mn / cutoff) / (r * lam)) for lam in lambdas]
    return sum(STARTS / len(lambdas) * exp(-lam * s) for lam, s in zip(lambdas, lowest)) / cutoff


def ways(u):
    """The spread of lambdas around `u`, and (K x residues, r) for each of WAYS."""
    lambdas = [solve_lambda(x) for x in np.linspace(u - 0.04, u + 0.04, 401)]
    lam = solve_lambda(u)
    k_mn, r = fit_line(lambdas)
    factor = (1 - exp(-lam)) / lam
    return lambdas, dict(zip(WAYS, [(STARTS, 1.0), (k_mn, r), (k_mn * factor, r)]))


def main(out):
    pf.use_style()
    fig, (one, mean) = pf.figure(pf.TWO_COLUMN_MM, 65, ncols=2)
    cutoffs = np.geomspace(0.1, 10, 200)

    u = ALPHABETS["hp_lehninger2"]
    _, constants = ways(u)
    fine = np.geomspace(0.1, 10, 4000)
    for way in WAYS[:2]:
        k_mn, r = constants[way]
        y = [found_over_promised([solve_lambda(u)], k_mn, r, c) for c in fine]
        one.plot(fine, y, color=COLORS[way])
    one.axhline(1, color="0.4", linestyle="--", linewidth=0.5)
    one.set(xscale="log", xlabel="E-value cutoff (hp_lehninger2)", ylabel="Chance regions found ÷ promised")
    one.set_xticks([0.1, 1, 10], ["0.1", "1", "10"])
    one.set_ylim(0, 1.6)

    for row, (alphabet, u) in enumerate(ALPHABETS.items()):
        lambdas, constants = ways(u)
        for way in WAYS:
            value = np.mean([found_over_promised(lambdas, *constants[way], c) for c in cutoffs])
            print(alphabet, way, f"{value:.6f}")
            label = way if row == 0 else None
            mean.plot(value, row, MARKERS[way], color=COLORS[way], markersize=5, label=label)
            near_one = abs(value - 1) < 0.05  # keep the number off the dashed line
            side = ("left" if value > 1 else "right") if near_one else "center"
            mean.annotate(f"{value:.2f}", (value, row), (0, 6), textcoords="offset points",
                          ha=side, fontsize=6)
    mean.axvline(1, color="0.4", linestyle="--", linewidth=0.5, label="1 = right")
    mean.set_yticks([0, 1], list(ALPHABETS))
    mean.set(xlim=(0, 1.6), ylim=(1.6, -0.6), xlabel="Chance regions found ÷ promised, mean over cutoffs")
    pf.shared_legend(fig)
    for ax, letter in zip((one, mean), "ab"):
        pf.panel_label(ax, letter)
    pf.save(fig, out)


if __name__ == "__main__":
    main(sys.argv[1])
