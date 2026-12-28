#!/usr/bin/env python3
"""Plot the distribution of the normalised region score x = lambda_pair * S that
`kmerseek index --ka-survival-out` wrote, with the fitted Karlin-Altschul line and the bins
it was read from.

    python scripts/plot_ka_survival.py survival_database.csv [survival_shuffled.csv ...] \\
        -o fig.png --subtitle "SCOPe40, hp_thomas_dill2 k = 12, C = 2, X = 8"

One column per CSV. Top row: regions in each bin of x, the points the line is fitted to.
Bottom row: the same regions summed (x at or above the bin). Grey band: the bins used.
Dotted line: 30 regions, the floor below which a bin is not fitted. The title of each
column gives r_database (1 means the closed-form per-pair lambda holds) with its
standard error over the fitted bins, and K. For an index that uses the closed form the line drawn
is the closed form's, in green, r_database is 1 by definition and has no error, and the dashed
outline, if there is one, is where a line was fitted and not used.
"""

import argparse
import csv
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

OBSERVED = "#1f77b4"
REFERENCE = "#7f7f7f"
FITTED = "#d62728"
CLOSED_FORM = "#009E73"
WINDOW = "#cfcfcf"
FLOOR = "#111111"
MIN_BIN_COUNT = 30


def reference_shuffles(meta):
    """How many shuffles each reference query had: 1 for a CSV written before the flag."""
    n_queries, n_reference = meta.get("n_queries"), meta.get("n_reference_queries")
    if not n_queries or not n_reference or int(n_reference) == 0:
        return 1
    return int(n_reference) / int(n_queries)


def load(path):
    rows = list(csv.DictReader(open(path)))
    if not rows:
        raise SystemExit(f"{path} has no curve to draw: no region was found when it was written")
    meta = rows[0]
    scores = [float(r["x"]) for r in rows]
    width = float(meta["bin_width"])
    survival = [int(r["n_regions_at_least"]) for r in rows]
    density = [survival[i] - (survival[i + 1] if i + 1 < len(survival) else 0) for i in range(len(survival))]
    window = [float(r["x"]) for r in rows if r["in_fit"] == "true"]
    # With --ka-reference-shuffles N the reference searched N times as many queries, so
    # its counts are divided by N to sit on the same scale as the real curve.
    shuffles = reference_shuffles(meta)
    ref_survival = [int(r["reference_n_regions_at_least"]) / shuffles if r.get("reference_n_regions_at_least") else 0 for r in rows]
    ref_density = [ref_survival[i] - (ref_survival[i + 1] if i + 1 < len(ref_survival) else 0) for i in range(len(ref_survival))]
    lam = float(meta["r_database"])
    per_bin = 1 - math.exp(-lam * width)
    # The fitted line comes from kmerseek's CSV, not recomputed here. Per bin it is the
    # survival line times per_bin; its intercept is read back from the first row.
    fit_survival = [float(r["fitted_n_regions_at_least"]) for r in rows]
    fit_density = [f * per_bin for f in fit_survival]
    ln_intercept = math.log(fit_density[0]) + lam * scores[0]
    return meta, scores, survival, density, window, fit_density, fit_survival, ln_intercept, ref_density, ref_survival, width


def is_closed_form(meta):
    """Whether K and r_database are the closed form's. A CSV without the column is older than it."""
    return meta.get("constants_source", "fitted") == "closed-form"


def slope_standard_error(scores, density, window, lam, ln_intercept):
    points = [(s, d) for s, d in zip(scores, density) if s in window and d > 0]
    n = len(points)
    mean_s = sum(s for s, _ in points) / n
    sxx = sum((s - mean_s) ** 2 for s, _ in points)
    residuals = [math.log(d) - (ln_intercept - lam * s) for s, d in points]
    return math.sqrt(sum(r * r for r in residuals) / (n - 2) / sxx)


def draw_column(axes, path, first_column, args_label=None):
    meta, scores, survival, density, window, fit_density, fit_survival, ln_intercept, ref_density, ref_survival, width = load(path)
    lam, k = float(meta["r_database"]), float(meta["k"])
    closed = is_closed_form(meta)
    error = "" if closed else f" ± {slope_standard_error(scores, density, window, lam, ln_intercept):.3f}"
    xmax = max(window or scores) + 12
    rows = [
        (density, fit_density, ref_density, "o", "", "regions in the bin (observed)"),
        (survival, fit_survival, ref_survival, "s", "none", "regions at or above the bin (observed, same regions summed)"),
    ]
    for ax, (observed, fitted, reference, marker, face, label) in zip(axes, rows):
        if any(reference):
            keep = [i for i, o in enumerate(reference) if o > 0 and scores[i] <= xmax]
            ax.plot([scores[i] for i in keep], [reference[i] for i in keep], "^", ms=3.5, mfc="none",
                    color=REFERENCE, label="the same queries shuffled keeping dipeptides: the fit stops where the real curve rises above this")
        if window and closed:
            ax.axvspan(min(window), max(window) + width, fill=False, ec=REFERENCE, ls="--", lw=1,
                       label="score bins of the fitted line, which is not used")
        elif window:
            ax.axvspan(min(window), max(window) + width, color=WINDOW, lw=0,
                       label=f"score bins the line is fitted on (≥ {MIN_BIN_COUNT} regions each)")
        keep = [i for i, o in enumerate(observed) if o > 0 and scores[i] <= xmax]
        style = dict(mfc=face) if face else {}
        ax.plot([scores[i] for i in keep], [observed[i] for i in keep], marker, ms=3.5,
                color=OBSERVED, label=label, **style)
        keep = [i for i in range(len(scores)) if scores[i] <= xmax]
        ax.plot([scores[i] for i in keep], [fitted[i] for i in keep], "-", color=CLOSED_FORM if closed else FITTED, lw=1.8,
                label="closed form: K from the composition, r_database 1" if closed
                else "fitted line: its slope, sign flipped, is r_database; K from its height")
        if ax is axes[0]:  # the floor is on regions in one bin, not on the summed counts
            ax.axhline(MIN_BIN_COUNT, color=FLOOR, ls=":", lw=1,
                       label=f"{MIN_BIN_COUNT} regions: bins below this are not fitted")
        ax.set_yscale("log")
        ax.set_ylim(0.5, max(observed) * 3)
        ax.spines[["top", "right"]].set_visible(False)
    label = args_label or f"{meta['null']} queries"
    axes[0].set_title(f"{label}\nr_database = {lam:.3f}{error}, K = {k:.4f}", fontsize=10, loc="left")
    axes[1].set_xlabel("x = λ_pair · S (nats)")
    if first_column:
        axes[0].set_ylabel(f"regions in each bin of x ({width:g} nat)")
        axes[1].set_ylabel("regions with x at or above the bin")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("csv", nargs="+")
    parser.add_argument("-o", "--output", required=True)
    parser.add_argument("--subtitle", default="")
    parser.add_argument("--labels", nargs="*", default=None, help="one title per CSV, in order")
    args = parser.parse_args()

    n = len(args.csv)
    fig, axes = plt.subplots(2, n, figsize=(4.5 * n, 7.6), dpi=150, sharex="col", squeeze=False)
    for j, path in enumerate(args.csv):
        label = args.labels[j] if args.labels and j < len(args.labels) else None
        draw_column([axes[0][j], axes[1][j]], path, first_column=(j == 0), args_label=label)
    handles = {}
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            handles.setdefault(l, h)
    fig.legend(handles.values(), handles.keys(), loc="upper center", bbox_to_anchor=(0.5, 0.92),
               ncol=2, frameon=False, fontsize=9)
    with_line = "r_database is the slope and K the height of ln(regions at x); the fit stops where the real curve rises above the shuffled one"
    computed = "closed form: K is computed from the database's class composition and r_database is 1; nothing is fitted"
    ways = {is_closed_form(load(path)[0]) for path in args.csv}
    title = "\n".join(text for closed, text in ((False, with_line), (True, computed)) if closed in ways)
    title += "\nS = matches − C × mismatches; λ_pair is the closed-form lambda for the pair's own compositions; ± is the slope's standard error"
    if args.subtitle:
        title += "\n" + args.subtitle
    fig.suptitle(title, fontsize=11, x=0.02, ha="left", y=1.0)
    fig.tight_layout(rect=(0, 0, 1, 0.83))
    fig.savefig(args.output, bbox_inches="tight")
    if args.output.endswith(".png"):
        fig.savefig(args.output[:-4] + ".svg", bbox_inches="tight")


if __name__ == "__main__":
    main()
