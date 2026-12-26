#!/usr/bin/env python3
"""Draw found over expected by query length for each count of places, and l(x).

    python plot_area_tables.py --tables DIR --database ecoli -o STEM

Reads options.csv and region_lengths.csv, which area_tables.py writes. Makes
STEM_found_over_expected and STEM_region_lengths as .pdf, .svg and .png.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pubfig as pf  # noqa: E402

GROUPS = ("under 150", "150 to 299", "300 to 499", "500 and more")
SETTINGS = {
    "hp_lehninger2": "hp_lehninger2, k = 15",
    "gbmr4": "gbmr4, k = 10",
    "protein20": "protein20, k = 5",
}
AREAS = {
    "residues": ("every position (residues)", pf.OKABE_ITO["orange"]),
    "score-length, one floor": ("where the region fits, first version", pf.OKABE_ITO["bluish_green"]),
    "score-length": ("where the region fits (score-length)", pf.OKABE_ITO["blue"]),
}
KINDS = {
    "random on random": ("random queries, random database", "o"),
    "shuffled E. coli": ("shuffled E. coli queries, real database", "^"),
}

MAX_X = 30  # nats; chance regions score less


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def plot_ratios(rows, database, stem):
    settings = [s for s in SETTINGS if any(r["alphabet"] == s for r in rows)]
    cutoffs = ("10.0", "1.0", "0.1")
    fig, axs = pf.figure(
        pf.TWO_COLUMN_MM, 20 + 48 * len(settings), nrows=len(settings), ncols=3,
        sharex=True, sharey=True, squeeze=False,
    )  # fmt: skip
    for i, setting in enumerate(settings):
        for ax, cutoff in zip(axs[i], cutoffs):
            ax.axhline(1, color="black", lw=0.5)
            ax.axhline(1.25, color=pf.GREY, lw=0.5, ls="--", label="1.25, the limit")
            for shift, (area, (name, colour)) in zip((-0.22, 0, 0.22), AREAS.items()):
                for kind, (label, marker) in KINDS.items():
                    y = {
                        r["group"]: float(r["found_over_expected"])
                        for r in rows
                        if (r["alphabet"], r["option"], r["database"]) == (setting, area, database)
                        and (r["query_kind"], r["cutoff"]) == (kind, cutoff)
                    }  # fmt: skip
                    ax.plot(
                        [j + shift for j in range(len(GROUPS))], [y[g] for g in GROUPS],
                        ls="", marker=marker, color=colour, label=f"{name}: {label}",
                    )  # fmt: skip
            ax.set_yscale("log")
            ticks = (0.1, 0.25, 0.5, 1, 2, 5, 10, 30)
            ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
            ax.minorticks_off()
            ax.set_xticks(
                range(len(GROUPS)), ["<150", "150-299", "300-499", "≥500"]
            )
            ax.annotate(
                f"{SETTINGS[setting]}; E ≤ {float(cutoff):g}", (0.98, 0.97),
                xycoords="axes fraction", ha="right", va="top",
            )  # fmt: skip
        axs[i][0].set_ylabel("Chance pairs found / expected")
    for ax in axs[-1]:
        ax.set_xlabel("Query length (aa)")
    for ax, letter in zip(axs.flat, "abcdefghi"):
        pf.panel_label(ax, letter)
    pf.shared_legend(fig, ncol=2)
    pf.save(fig, f"{stem}_found_over_expected")


def plot_lengths(rows, database, query_length, stem):
    """l(x) over the scores chance regions reach, with a query that is shorter than some."""
    fig, ax = pf.figure(pf.ONE_COLUMN_MM, 80)
    colours = (pf.OKABE_ITO["bluish_green"], pf.OKABE_ITO["reddish_purple"], "black")
    for colour, setting in zip(colours, SETTINGS):
        for measured, fill in ((True, colour), (False, "white")):
            points = [
                (float(r["x"]), float(r["mean_region_length"]))
                for r in rows
                if (r["setting"], r["database"]) == (setting, database)
                and (r["from"] == "own") == measured
                and float(r["x"]) <= MAX_X
            ]
            if points:
                what = "measured" if measured else "filled in"
                ax.plot(
                    *zip(*points), ls="", marker="o", color=colour, mfc=fill,
                    label=f"{SETTINGS[setting]}, {what}",
                )  # fmt: skip
    ax.axhline(
        query_length, color=pf.GREY, ls="--",
        label=f"query of {query_length} aa: counted as one place above this line",
    )  # fmt: skip
    ax.set_xlabel("Region score x (nats)")
    ax.set_ylabel("Mean length of chance regions (aa)")
    pf.shared_legend(fig, ncol=1)
    pf.save(fig, f"{stem}_region_lengths")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--tables", required=True, type=Path)
    parser.add_argument("--database", default="ecoli")
    parser.add_argument("--query-length", type=int, required=True, help="drawn over l(x)")
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    pf.use_style()
    plot_ratios(read(args.tables / "options.csv"), args.database, args.output)
    lengths = read(args.tables / "region_lengths.csv")
    plot_lengths(lengths, args.database, args.query_length, args.output)


if __name__ == "__main__":
    main()
