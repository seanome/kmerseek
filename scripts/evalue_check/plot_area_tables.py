#!/usr/bin/env python3
"""Draw found over expected by query length for each count of places, and l(x).

    python plot_area_tables.py --tables DIR --database ecoli --query-length 51 -o STEM

Reads options.csv and region_lengths.csv, which area_tables.py writes. Makes
STEM_found_over_expected, STEM_short_queries (queries under 150 residues, every alphabet, both
databases) and STEM_region_lengths as .pdf, .svg and .png. With a bcl2_places.csv in DIR it also
makes STEM_bcl2_places. That table is only in docs/ka_area: it holds the numbers of the Rust test
`same_x_same_evalue`, which checks it, and no script writes it. The tables in docs/ka_area/ksizes
and ksizes_uniref50 are for --only-short.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pubfig as pf  # noqa: E402

GROUPS = ("under 150", "150 to 299", "300 to 499", "500 and more")
KSIZES = {"gbmr4": 10, "protein20": 5}  # k of the runs behind the tables; 15 for the rest
SETTINGS = {a: f"{a}, k = {KSIZES.get(a, 15)}" for a in ("hp_lehninger2", "gbmr4", "protein20")}
AREAS = {
    "residues": ("every position (residues)", pf.OKABE_ITO["orange"]),
    "score-length, one floor": ("where the region fits, one floor under the product", pf.OKABE_ITO["bluish_green"]),
    "score-length": ("where the region fits (score-length)", pf.OKABE_ITO["blue"]),
}
KINDS = {
    "random on random": ("random queries, random database", "o"),
    "shuffled E. coli": ("shuffled E. coli queries, real database", "^"),
}

MAX_X = 30  # nats; chance regions score less


def reference_lines(ax):
    ax.axhline(1, color="black", lw=0.5, label="1, as many as the E-values promise")
    ax.axhline(1.25, color=pf.GREY, lw=0.5, ls="--", label="1.25, the limit")


def bottom(ratios):
    """Bottom of a ratio axis: 0.04, or lower to show every ratio above 0."""
    return min(0.04, 0.6 * min(r for r in ratios if r > 0))


def draw_ratios(ax, x, y, marker, colour, label, **style):
    """Ratios on a log axis. A group in which no pair was found has no place on it: it gets a
    grey cross at the bottom."""
    points = [p for p in zip(x, y) if p[1] > 0]
    if points:
        ax.plot(*zip(*points), ls="", marker=marker, color=colour, label=label, **style)
    zeros = [a for a, b in zip(x, y) if b == 0]
    if zeros:
        ax.plot(
            zeros, [0.04] * len(zeros), transform=ax.get_xaxis_transform(), ls="", marker="x", color=pf.GREY, ms=2.5,
            label="no pair found",
        )  # fmt: skip


def setting(name):
    """(alphabet, k) of a name in the tables: "gbmr4", or "hp_lehninger2.k19" with its k."""
    alphabet, _, k = name.partition(".k")
    return alphabet, int(k or KSIZES.get(alphabet, 15))


def alphabet_positions(alphabets):
    """x of each alphabet, two-class ones first, with a gap where the number of classes changes."""
    size = {"gbmr4": 4, "protein20": 20}
    classes = {a: size.get(setting(a)[0], 2) for a in alphabets}
    ordered = sorted(alphabets, key=classes.get)
    gaps = {2: 0, 4: 0.7, 20: 1.4}
    return {a: i + gaps[classes[a]] for i, a in enumerate(ordered)}


# lambda x score of the two regions the test scores: 14 and 40, lambda = ln of the golden ratio
BCL2_SCORES = {14: 6.74, 40: 19.25}


def plot_bcl2(rows, stem):
    """Mean lengths and places behind the test `same_x_same_evalue`, for two query lengths."""
    fig, axs = pf.figure(pf.TWO_COLUMN_MM, 60, ncols=3, sharex=True)
    x = [float(r["x"]) for r in rows]
    queries = {239: pf.OKABE_ITO["vermillion"], 51: pf.OKABE_ITO["reddish_purple"]}
    axs[0].plot(x, [float(r["mean_length"]) for r in rows], "o", color="black", ms=2,
                label="mean length of chance regions")  # fmt: skip
    for length, colour in queries.items():
        name = "all of BCL-2, 239 aa" if length == 239 else "first 51 aa of BCL-2"
        axs[0].axhline(length, color=colour, ls=":", label=f"length of the query: {name}")
        places = [float(r[f"places_in_{length}_residues"]) for r in rows]
        axs[1].plot(x, places, "o", color=colour, ms=2, label=f"query: {name}")
    axs[2].plot(x, [float(r["places_in_database"]) for r in rows], "o",
                color=pf.OKABE_ITO["sky_blue"], ms=2, label="database: 25 proteins")  # fmt: skip
    for ax, letter in zip(axs, "abc"):
        for score, at in BCL2_SCORES.items():
            ax.axvline(at, color=pf.GREY, lw=0.5, ls="--", label="region scores 14 and 40")
        pf.panel_label(ax, letter)
        ax.set_xlabel("Region score x (nats)")
    axs[0].set_ylabel("Length (aa)")
    axs[1].set_ylabel("Places in the query")
    axs[1].set_yscale("log")
    axs[1].set_yticks([1, 10, 100], ["1", "10", "100"])
    axs[2].set_ylabel("Places in the database")
    axs[2].set_ylim(0, 10000)
    pf.shared_legend(fig, ncol=2)
    pf.save(fig, f"{stem}_bcl2_places")


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def plot_ratios(rows, database, stem):
    settings = [s for s in SETTINGS if any(r["alphabet"] == s for r in rows)]
    if not settings:
        raise SystemExit(f"none of {', '.join(SETTINGS)} in the tables; draw with --only-short")
    cutoffs = ("10.0", "1.0", "0.1")
    fig, axs = pf.figure(
        pf.TWO_COLUMN_MM, 20 + 48 * len(settings), nrows=len(settings), ncols=3,
        sharex=True, sharey=True, squeeze=False,
    )  # fmt: skip
    lowest = bottom(
        float(r["found_over_expected"])
        for r in rows
        if r["alphabet"] in settings and r["database"] == database and r["query_kind"] in KINDS
    )
    for i, setting in enumerate(settings):
        for ax, cutoff in zip(axs[i], cutoffs):
            reference_lines(ax)
            for shift, (area, (name, colour)) in zip((-0.22, 0, 0.22), AREAS.items()):
                for kind, nudge in zip(KINDS, (-0.04, 0.04)):
                    label, marker = KINDS[kind]
                    y = {
                        r["group"]: float(r["found_over_expected"])
                        for r in rows
                        if (r["alphabet"], r["option"], r["database"]) == (setting, area, database)
                        and (r["query_kind"], r["cutoff"]) == (kind, cutoff)
                    }  # fmt: skip
                    if not y:
                        continue
                    x = [j + shift + nudge for j in range(len(GROUPS))]
                    draw_ratios(ax, x, [y[g] for g in GROUPS], marker, colour, f"{name}: {label}")
            ax.set_yscale("log")
            ax.set_ylim(lowest, 100)
            ticks = [t for t in (0.01, 0.03, 0.1, 0.25, 0.5, 1, 2, 5, 10, 30) if t > lowest]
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


def plot_short(rows, stem):
    """Queries under 150 residues: every alphabet and count, on both databases."""
    places = alphabet_positions(dict.fromkeys(r["alphabet"] for r in rows))
    databases = list(dict.fromkeys(r["database"] for r in rows))
    cutoffs = ("10.0", "1.0", "0.1")
    fig, axs = pf.figure(
        pf.TWO_COLUMN_MM, 45 + 45 * len(databases), nrows=len(databases), ncols=3,
        sharex=True, sharey=True, squeeze=False,
    )  # fmt: skip
    ratio = {
        (r["database"], r["cutoff"], r["option"], r["query_kind"], r["alphabet"]): float(
            r["found_over_expected"]
        )
        for r in rows
        if r["group"] == "under 150"
    }
    lowest = bottom(value for key, value in ratio.items() if key[3] in KINDS)
    ticks = [t for t in (0.001, 0.01, 0.1, 0.25, 0.5, 1, 2, 5, 10, 30, 100) if t > lowest]
    for i, database in enumerate(databases):
        for ax, cutoff in zip(axs[i], cutoffs):
            reference_lines(ax)
            for shift, (area, (name, colour)) in zip((-0.25, 0, 0.25), AREAS.items()):
                if not any(r["option"] == area for r in rows):
                    continue
                for kind, nudge in zip(KINDS, (-0.05, 0.05)):
                    label, marker = KINDS[kind]
                    y = [ratio[database, cutoff, area, kind, a] for a in places]
                    x = [at + shift + nudge for at in places.values()]
                    draw_ratios(ax, x, y, marker, colour, f"{name}: {label}", ms=2.5)
            ax.set_yscale("log")
            ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
            ax.set_ylim(lowest, 1000)
            ax.minorticks_off()
            labels = ["{}, k = {}".format(*setting(a)) for a in places]
            ax.set_xticks(list(places.values()), labels, rotation=90)
            ax.annotate(
                f"{database} database; E ≤ {float(cutoff):g}", (0.98, 0.97),
                xycoords="axes fraction", ha="right", va="top",
            )  # fmt: skip
        axs[i][0].set_ylabel("Chance pairs found / expected")
    for ax, letter in zip(axs.flat, "abcdef"):
        pf.panel_label(ax, letter)
    pf.shared_legend(fig, ncol=2)
    pf.save(fig, f"{stem}_short_queries")


def plot_lengths(rows, database, query_length, stem):
    """l(x) over the scores chance regions reach, with a query that is shorter than some."""
    fig, ax = pf.figure(pf.ONE_COLUMN_MM, 80)
    colours = (pf.OKABE_ITO["vermillion"], pf.OKABE_ITO["reddish_purple"], "black")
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
        query_length, color="black", ls=":",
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
    parser.add_argument("--query-length", type=int, default=51, help="drawn over l(x)")
    parser.add_argument(
        "--only-short",
        action="store_true",
        help="only the short-query figure, the one for runs at several k (docs/ka_area/ksizes)",
    )
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    pf.use_style()
    options = read(args.tables / "options.csv")
    plot_short(options, args.output)
    if args.only_short:
        return
    plot_ratios(options, args.database, args.output)
    lengths = read(args.tables / "region_lengths.csv")
    plot_lengths(lengths, args.database, args.query_length, args.output)
    places = args.tables / "bcl2_places.csv"
    if places.exists():
        plot_bcl2(read(places), args.output)


if __name__ == "__main__":
    main()
