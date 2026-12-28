#!/usr/bin/env python3
"""Regions in each half-nat bin of a calibration fit, and the lines K and r_database give.

    python scripts/plot_fit_bins.py --out docs/images/ka_fit_bins_ecoli_hp_k19_protein20_k6

The two curves are --ka-survival-out of `kmerseek index --ka-constants fitted` on the E. coli K-12
reference proteome (UP000000625, UniProt 2026_04): hp_lehninger2 at k=19 and protein20 at k=6.
"""

import argparse
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pubfig as pf  # noqa: E402


CURVES = Path(__file__).resolve().parents[1] / "docs/images/ka_fit_curves"


def load(path):
    """(lower edge, regions, in the fitted range) of each bin, and the fit's numbers."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    above = [int(r["n_regions_at_least"]) for r in rows] + [0]
    bins = [(float(r["x"]), above[i] - above[i + 1], r["in_fit"] == "true") for i, r in enumerate(rows)]
    return bins, {c: float(rows[0][c]) for c in (
        "k", "r_database", "lambda_analytic", "match_probability", "query_residues",
        "database_residues", "bin_width")}  # fmt: skip


def closed_form_k(u, lam):
    """K at mismatch penalty 2 (docs/evalue.md)."""
    return (u * math.exp(lam) - 2 * (1 - u) * math.exp(-2 * lam)) * (1 - math.exp(-lam))


def per_bin(x, k, r, m):
    space = m["query_residues"] * m["database_residues"]
    return k * space * (1 - math.exp(-r * m["bin_width"])) * math.exp(-r * x)


def draw(ax, path, title):
    bins, m = load(path)
    lo, hi = (f(x for x, _, used in bins if used) for f in (min, max))
    shown = [b for b in bins if lo - 3 <= b[0] <= hi + 3 and b[1] > 0]
    ax.axvspan(lo, hi + m["bin_width"], color=pf.GREY, alpha=0.2, lw=0, label="fitted range")
    lines = (("fitted line", m["k"], m["r_database"], "vermillion"),
             ("closed form", closed_form_k(m["match_probability"], m["lambda_analytic"]), 1.0, "blue"))  # fmt: skip
    edges = [lo - 3, hi + 3]
    for name, k, r, colour in lines:
        ax.plot(edges, [per_bin(x, k, r, m) for x in edges], color=pf.OKABE_ITO[colour], label=name)
    ax.plot([b[0] for b in shown], [b[1] for b in shown], "o", color="black", ms=3, label="regions found")
    n = 4 / m["lambda_analytic"]
    ax.text(0.97, 0.97, f"{n:.1f} raw scores in 4 nats\nr_database {m['r_database']:.2f}",
            transform=ax.transAxes, ha="right", va="top")  # fmt: skip
    ax.set_yscale("log")
    ax.yaxis.set_major_formatter(lambda y, _: f"{y:,.0f}" if y >= 1 else f"{y:g}")
    ax.set_xlabel("Normalised score x = λS (nats)")
    ax.text(0.5, 1.01, title, transform=ax.transAxes, ha="center", va="bottom")
    print(title, "bins in range:", [b[1] for b in bins if b[2]])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--hp", type=Path, default=CURVES / "ecoli_hp_lehninger2_k19.csv")
    parser.add_argument("--protein20", type=Path, default=CURVES / "ecoli_protein20_k6.csv")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    pf.use_style()
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 75, ncols=2)
    draw(axs[0], args.hp, "hp_lehninger2, k=19, E. coli")
    draw(axs[1], args.protein20, "protein20, k=6, E. coli")
    axs[0].set_ylabel("Regions in each half-nat bin")
    for ax, letter in zip(axs, "ab"):
        pf.panel_label(ax, letter)
    pf.shared_legend(fig)
    pf.save(fig, args.out)


if __name__ == "__main__":
    main()
