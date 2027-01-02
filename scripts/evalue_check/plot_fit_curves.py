"""Draw the counts that K is fitted on, for gbmr4 and polarity4, on random and real proteins.

Usage: plot_fit_curves.py docs/evalue_check out_prefix
"""

import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pubfig as pf  # noqa: E402

KSIZE = {"gbmr4": 10, "polarity4": 13}  # in the order of alphabet_order.py
# K of the closed form, from the index log of the same alphabet, k-mer size and database.
FORMULA_K = {
    ("polarity4", "ecoli.random_db"): 0.4002,
    ("polarity4", "ecoli"): 0.4057,
    ("gbmr4", "ecoli.random_db"): 0.3349,
    ("gbmr4", "ecoli"): 0.3315,
}
DATABASES = {"ecoli.random_db": "random proteins", "ecoli": "real E. coli proteins"}


def draw(ax, rows, ksize, formula_k):
    x = [float(r["x"]) for r in rows]
    found = [int(r["n_regions_at_least"]) for r in rows]
    fitted = [float(r["fitted_n_regions_at_least"]) for r in rows]
    window = [v for v, r in zip(x, rows) if r["in_fit"] == "true"]
    places = fitted[0] * math.exp(float(rows[0]["r_database"]) * x[0]) / float(rows[0]["k"])
    lowest = ksize * float(rows[0]["lambda_analytic"])
    ax.axvspan(window[0], window[-1], color="#F2ECE0", lw=0, zorder=0, label="scores used for the fit")
    ax.axvline(lowest, color="black", lw=0.8, zorder=1, label="score of one matching k-mer")
    shown = [(a, b) for a, b in zip(x, found) if b > 0 and a <= 30]
    ax.plot(*zip(*shown), "o", ms=2.4, mew=0, color=pf.GREY, zorder=2, label="chance matches found")
    ax.plot(x, fitted, color=pf.OKABE_ITO["blue"], lw=1, zorder=3, label="expected, fitted K")
    formula = [formula_k * places * math.exp(-v) for v in x]
    ax.plot(x, formula, color=pf.OKABE_ITO["vermillion"], lw=1, zorder=3, label="expected, K from the formula")
    ax.set_yscale("log")
    ax.set_ylim(1, 1e7)
    ax.set_xlim(0, 30)
    ax.set_yticks([1, 100, 10_000, 1_000_000], ["1", "100", "10,000", "1,000,000"])
    ax.minorticks_off()


def main(folder, prefix):
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 110, nrows=2, ncols=2, sharex=True, sharey=True)
    for i, (alphabet, ksize) in enumerate(KSIZE.items()):
        for j, (db, words) in enumerate(DATABASES.items()):
            with open(Path(folder) / f"fit_curve_{alphabet}_{db}.csv", newline="") as handle:
                rows = list(csv.DictReader(handle))
            draw(axs[i][j], rows, ksize, FORMULA_K[alphabet, db])
            axs[i][j].text(0.98, 0.95, f"{alphabet}, k = {ksize}\n{words}", ha="right", va="top",
                           transform=axs[i][j].transAxes)  # fmt: skip
            pf.panel_label(axs[i][j], "abcd"[2 * i + j])
    fig.supxlabel("Score of the match (lambda × score)", fontsize=7)
    fig.supylabel("Matches with at least this score", fontsize=7)
    pf.shared_legend(fig, ncol=3)
    pf.save(fig, prefix)


if __name__ == "__main__":
    main(*sys.argv[1:])
