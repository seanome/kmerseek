#!/usr/bin/env python3
"""Why four --ka-seed fits of one index can disagree while the half-fit check says nothing.

    python fit_window.py counts --setting gbmr4=<folder of fit_stability.sbatch> ... > bins.tsv
    python fit_window.py table bins.tsv > windows.tsv
    python fit_window.py halves bins.tsv > split_halves.tsv
    python fit_window.py plot bins.tsv -o <path without suffix>
    python fit_window.py one-kmer --setting polarity4:12=<folder> ... > one_kmer.tsv
    python fit_window.py plot-one-kmer --setting polarity4:12=<folder> -o <path without suffix>

`counts` keeps what the fit reads from each --ka-survival-out CSV: matched regions per bin of
the score x, for the calibration proteins and for their shuffled copies. The other commands
refit from those counts. `fit` is `fit_bins_with_reference` of src/rust/evalue.rs; every command
that refits first checks that it gives back each stored K and r_database. `one-kmer` asks which
fits read scores below that of one matching k-mer, and refits from that score up.
"""

import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np

# As in src/rust/evalue.rs.
BIN_WIDTH, MIN_BIN_COUNT, FIT_WINDOW, MIN_FIT_POINTS = 0.5, 30, 8, 4
REFERENCE_BASE, BEND_SIGMAS, BEND_SLACK = 8, 2.0, 0.05
MAX_FOLD, MAX_SLOPE_GAP = 1.25, 0.10

DATABASES = {
    "ecoli": "E. coli",
    "yeast": "yeast",
    "ecoli.random_db": "random E. coli",
}
SEEDS = (1, 2, 3, 4)
# First bin of the shared window, x = 12 to 15.5: below the scores where relatives add regions.
SHARED_LOW = 24
# No fit reads a score above 23; the few regions higher up are not kept.
HIGHEST_X = 30
# Where each seed's name goes in the figure, in points, clear of both lines.
LABEL_OFFSETS = {1: (5, 0), 2: (-5, 0), 3: (24, -9), 4: (-5, 0)}
COLUMNS = (
    "setting database seed x regions shuffled_regions K r_database "
    "residue_pairs_per_query n_queries"
).split()


def line(xs, ys):
    """Least squares; (slope, intercept)."""
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    dx = xs - xs.mean()
    slope = float((dx * (ys - ys.mean())).sum() / (dx * dx).sum())
    return slope, float(ys.mean() - slope * xs.mean())


def read_line(counts, bins):
    """(r_database, intercept, first bin, last bin) of the line through these bins."""
    slope, intercept = line(bins, [math.log(counts[b]) for b in bins])
    return (-slope / BIN_WIDTH, intercept, bins[0], bins[-1]) if slope < 0 else None


def fit(counts, shuffled, lowest=0):
    """The fit kmerseek makes, or None. Both arguments are {bin: regions}. With `lowest`, bins
    below that one are left out of the fit and of the comparison with the shuffled copies,
    which kmerseek does not do."""
    bins = [b for b in range(min(counts), max(counts) + 1) if b != 0]
    peak = max(bins, key=lambda b: (counts.get(b, 0), b))
    enough = [
        b
        for b in bins
        if b > peak
        and b >= lowest
        and min(counts.get(b, 0), shuffled.get(b, 0)) >= MIN_BIN_COUNT
    ]
    if len(enough) < MIN_FIT_POINTS:
        return None
    ratios = [math.log(counts[b] / shuffled[b]) for b in enough]
    used = min(REFERENCE_BASE, len(enough))
    slope, intercept = line(enough[:used], ratios[:used])
    while used < len(enough):
        b = enough[used]
        noise = math.sqrt(1 / counts[b] + 1 / shuffled[b])
        excess = ratios[used] - (intercept + slope * b)
        if excess > BEND_SIGMAS * noise + BEND_SLACK:
            break
        used += 1
    return read_line(counts, enough[max(0, used - FIT_WINDOW) : used])


def log_k(found, residue_pairs):
    """ln K of a fit whose queries times database is `residue_pairs` residues squared."""
    per_bin = 1 - math.exp(-found[0] * BIN_WIDTH)
    return found[1] - math.log(residue_pairs * per_bin)


def times_apart(params, evalue):
    """Highest over lowest E-value the fits give one score, read where they give about
    `evalue`: the same score as `fit_stability_table.py seeds`. `params` is (ln K, r_database,
    residue pairs of a mean query) of each fit."""
    x = sum((k + math.log(pairs)) / r for k, r, pairs in params) / len(params)
    x -= math.log(evalue) * len(params) / sum(r for _, r, _ in params)
    logs = [k - r * x for k, r, _ in params]
    return math.exp(max(logs) - min(logs))


def counts_rows(settings):
    """The rows of bins.tsv; bins with neither count, or above HIGHEST_X, are left out."""
    for name, folder in settings:
        for database, label in DATABASES.items():
            for seed in SEEDS:
                path = Path(folder) / f"{database}.seed{seed}.fit.csv"
                with open(path, newline="") as f:
                    rows = list(csv.DictReader(f))
                yield from index_rows(name, label, seed, rows)


def index_rows(name, label, seed, rows):
    head = rows[0]
    pairs = int(head["query_residues"]) * int(head["database_residues"])
    fixed = (head["k"], head["r_database"], pairs / int(head["n_queries"]))
    columns = ("n_regions_at_least", "reference_n_regions_at_least")
    for row, above in zip(rows, rows[1:] + [{}]):
        # A blank count is a bin outside the shuffled copies' scores: no regions there.
        here = [int(row[c]) - int(above.get(c) or 0) if row[c] else 0 for c in columns]
        if any(here) and float(row["x"]) <= HIGHEST_X:
            yield (name, label, seed, f"{float(row['x']):g}", *here, *fixed) + (
                head["n_queries"],
            )


def read_bins(path):
    """{(setting, database): [one dict per seed]}, each with its stored fit reproduced."""
    groups, seen = {}, {}
    with open(path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (row["setting"], row["database"], row["seed"])
            if key not in seen:
                per_query = float(row["residue_pairs_per_query"])
                seen[key] = {
                    "seed": int(row["seed"]),
                    "counts": {},
                    "shuffled": {},
                    "per_query": per_query,
                    "pairs": per_query * int(row["n_queries"]),
                    "stored": (float(row["K"]), float(row["r_database"])),
                }
                groups.setdefault(key[:2], []).append(seen[key])
            b = round(float(row["x"]) / BIN_WIDTH)
            seen[key]["counts"][b] = int(row["regions"])
            seen[key]["shuffled"][b] = int(row["shuffled_regions"])
    for key, index in seen.items():
        index["fit"] = fit(index["counts"], index["shuffled"])
        k, r = math.exp(log_k(index["fit"], index["pairs"])), index["fit"][0]
        if not np.allclose((k, r), index["stored"], rtol=1e-9):
            raise ValueError(f"{key}: refit gives K {k}, r_database {r}")
    return groups


def params_of(index, found):
    return log_k(found, index["pairs"]), found[0], index["per_query"]


def shared_fits(indexes, low=SHARED_LOW):
    """Every index's line read on the same bins; None where a bin is empty."""
    bins = list(range(low, low + FIT_WINDOW))
    if any(not i["counts"].get(b) for i in indexes for b in bins):
        return None
    fits = [read_line(i["counts"], bins) for i in indexes]
    return None if None in fits else fits


def excess_over_shuffled(indexes, low):
    """Regions of the proteins over regions of their shuffled copies, x = low to low + 3.5."""
    bins = range(2 * low, 2 * low + FIT_WINDOW)
    real, shuffled = (
        sum(i[of].get(b, 0) for i in indexes for b in bins)
        for of in ("counts", "shuffled")
    )
    return real / shuffled if shuffled else float("nan")


def table(groups):
    """One row per setting and database: where the seeds were read and how far apart they are."""
    yield (
        "setting",
        "database",
        "scores read, seeds 1 to 4",
        "r_database, seeds 1 to 4",
        "r_database, all read at x 12-15.5",
        "times apart at E = 1",
        "same, all read at x 12-15.5",
        "times apart at E = 0.001",
        "same, all read at x 12-15.5",
        "regions over shuffled, x 12-15.5",
        "regions over shuffled, x 16-19.5",
    )
    for (setting, database), indexes in groups.items():
        # protein20's bins are not on a line, so no window of it is a fair comparison.
        shared = None if setting == "protein20" else shared_fits(indexes)
        own = [params_of(i, i["fit"]) for i in indexes]
        same = shared and [params_of(i, f) for i, f in zip(indexes, shared)]
        cells = []
        for evalue in (1, 1e-3):
            cells.append(f"{times_apart(own, evalue):.3g}")
            cells.append(f"{times_apart(same, evalue):.3g}" if same else "not read")
        yield (
            setting,
            database,
            ", ".join(f"{i['fit'][2] / 2:g}-{i['fit'][3] / 2:g}" for i in indexes),
            ", ".join(f"{i['fit'][0]:.3f}" for i in indexes),
            ", ".join(f"{f[0]:.3f}" for f in shared) if shared else "not read",
            *cells,
            f"{excess_over_shuffled(indexes, 12):.2f}",
            f"{excess_over_shuffled(indexes, 16):.2f}",
        )


def split(counts, rng):
    """Every region sent to one of two halves by a fair coin."""
    bins, totals = list(counts), np.array(list(counts.values()))
    first = rng.binomial(totals, 0.5)
    return dict(zip(bins, first.tolist())), dict(zip(bins, (totals - first).tolist()))


def simulate_halves(index, rng, repeats):
    """(share of splits that warn, mean half slope, share with the full slope outside both)."""
    k, r, per_query = params_of(index, index["fit"])
    x = (k + math.log(per_query)) / r
    warned, outside, slopes = 0, 0, []
    for _ in range(repeats):
        halves = zip(split(index["counts"], rng), split(index["shuffled"], rng))
        fits = [fit(c, s) for c, s in halves]
        if None in fits:
            continue
        (k_a, r_a), (k_b, r_b) = ((log_k(f, index["pairs"] / 2), f[0]) for f in fits)
        fold = math.exp(abs(k_a - k_b - (r_a - r_b) * x))
        warned += fold > MAX_FOLD or abs(r_a - r_b) > MAX_SLOPE_GAP
        outside += not min(r_a, r_b) <= r <= max(r_a, r_b)
        slopes += [r_a, r_b]
    done = len(slopes) / 2
    return warned / done, sum(slopes) / len(slopes), outside / done


def halves(groups, repeats=1000):
    """What the half-fit check says when the halves differ by counting noise alone."""
    yield (
        "setting",
        "database",
        "seed",
        "r_database",
        "mean r_database of a half",
        "chance of a warning",
        "chance the full slope is outside both halves",
    )
    rng = np.random.default_rng(1)
    for (setting, database), indexes in groups.items():
        for index in indexes:
            warned, slope, outside = simulate_halves(index, rng, repeats)
            yield (
                setting,
                database,
                index["seed"],
                f"{index['fit'][0]:.3f}",
                f"{slope:.3f}",
                f"{warned:.2f}",
                f"{outside:.2f}",
            )


def one_kmer_index(path, ksize):
    """One index's counts, its fit, and its fit from the score of one matching k-mer up."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    head, counts, shuffled = rows[0], {}, {}
    for row in index_rows("", "", 0, rows):
        b = round(float(row[3]) / BIN_WIDTH)
        counts[b], shuffled[b] = row[4:6]
    per_query = float(row[8])
    index = {"counts": counts, "shuffled": shuffled, "per_query": per_query}
    index["pairs"] = per_query * int(head["n_queries"])
    index["one_kmer"] = ksize * float(head["lambda_analytic"])
    index["fit"] = fit(counts, shuffled)
    k, r = math.exp(log_k(index["fit"], index["pairs"])), index["fit"][0]
    if not np.allclose((k, r), (float(head["k"]), float(head["r_database"]))):
        raise ValueError(f"{path}: refit gives K {k}, r_database {r}")
    index["from_one"] = fit(counts, shuffled, math.ceil(index["one_kmer"] / BIN_WIDTH))
    return index


def one_kmer_groups(settings):
    """(name, ksize, database, [index per seed]); each setting is (NAME:KSIZE, folder)."""
    for setting, folder in settings:
        name, ksize = setting.rsplit(":", 1)
        for database, label in DATABASES.items():
            paths = [Path(folder) / f"{database}.seed{s}.fit.csv" for s in SEEDS]
            if all(p.exists() for p in paths):
                yield name, ksize, label, [one_kmer_index(p, int(ksize)) for p in paths]


def one_kmer_table(settings):
    """One row per setting and database: the bins read below one k-mer, and both fits."""
    yield (
        "setting",
        "k",
        "database",
        "score x of one k-mer, seeds 1 to 4",
        "scores read, seeds 1 to 4",
        "bins read that start below one k-mer",
        "bins left if those are dropped",
        "r_database",
        "scores read from one k-mer up",
        "r_database from one k-mer up",
        "times apart at E = 1",
        "same, from one k-mer up",
        "times apart at E = 0.001",
        "same, from one k-mer up",
    )
    for name, ksize, label, indexes in one_kmer_groups(settings):
        below = [
            sum(
                b * BIN_WIDTH < i["one_kmer"]
                for b in range(i["fit"][2], i["fit"][3] + 1)
            )
            for i in indexes
        ]
        read = [i["fit"][3] - i["fit"][2] + 1 for i in indexes]
        cells = []
        for evalue in (1, 1e-3):
            for which in ("fit", "from_one"):
                if any(i[which] is None for i in indexes):
                    cells.append("no fit")
                else:
                    apart = times_apart(
                        [params_of(i, i[which]) for i in indexes], evalue
                    )
                    cells.append(f"{apart:.3g}")
        spans, slopes = (
            {
                which: ", ".join(
                    show(i[which]) if i[which] else "no fit" for i in indexes
                )
                for which in ("fit", "from_one")
            }
            for show in (
                lambda f: f"{f[2] / 2:g}-{f[3] / 2:g}",
                lambda f: f"{f[0]:.3f}",
            )
        )
        yield (
            name,
            ksize,
            label,
            ", ".join(f"{i['one_kmer']:.1f}" for i in indexes),
            spans["fit"],
            ", ".join(map(str, below)),
            ", ".join(str(r - b) for r, b in zip(read, below)),
            slopes["fit"],
            spans["from_one"],
            slopes["from_one"],
            *cells,
        )


def plot_one_kmer(settings, output):
    """Regions of real over shuffled proteins against x, one line per seed, E. coli."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    import pubfig as pf

    name, ksize, _, indexes = next(one_kmer_groups(settings))
    pf.use_style()
    fig, ax = pf.figure(pf.ONE_COLUMN_MM, 75)
    for n, i in enumerate(indexes):
        bins = [
            b
            for b in range(10, 46)
            if min(i["counts"].get(b, 0), i["shuffled"].get(b, 0)) >= MIN_BIN_COUNT
        ]
        ratios = {b: i["counts"][b] / i["shuffled"][b] for b in bins}
        read = [b for b in bins if i["fit"][2] <= b <= i["fit"][3]]
        for some, colour, width, label in (
            (bins, pf.OKABE_ITO["blue"], 0.5, "one of four draws of 200 proteins"),
            (
                read,
                pf.OKABE_ITO["vermillion"],
                1.5,
                "scores kmerseek reads its fit from",
            ),
        ):
            ax.plot(
                [b / 2 for b in some],
                [ratios[b] for b in some],
                color=colour,
                lw=width,
                label=None if n else label,
            )
    one = sum(i["one_kmer"] for i in indexes) / len(indexes)
    ax.axvline(one, color="black", lw=0.5, ls="--", label="score of one matching k-mer")
    ax.axhline(1, color="0.7", lw=0.5, zorder=0)
    ax.set_xlabel("Score x of a matched region")
    ax.set_ylabel(
        f"Regions, real over shuffled proteins\n({name}, k = {ksize}, E. coli)"
    )
    pf.shared_legend(fig, ncol=1)
    pf.save(fig, output)


def draw_slopes(ax, indexes, colours):
    """r_database read on every window of 8 bins, and where each seed's fit was read."""
    lows = range(20, 37)
    for of, colour, label in (
        ("shuffled", "0.55", "shuffled copies, four seeds added up"),
        ("counts", colours["blue"], "calibration proteins, four seeds added up"),
    ):
        total = {b: sum(i[of].get(b, 0) for i in indexes) for b in range(20, 60)}
        ys = [
            read_line(total, list(range(low, low + FIT_WINDOW)))[0]
            for low in lows
            if min(total[b] for b in range(low, low + FIT_WINDOW)) >= MIN_BIN_COUNT
        ]
        middles = [low / 2 + 1.75 for low in lows][: len(ys)]
        ax.plot(middles, ys, color=colour, label=label, zorder=2)
    label = "the fits kmerseek makes, one per seed"
    for index in indexes:
        r, _, low, high = index["fit"]
        ax.scatter((low + high) / 4, r, marker="D", s=14, zorder=3, label=label)
        ax.collections[-1].set_color(colours["vermillion"])
        ax.annotate(
            f"seed {index['seed']}",
            ((low + high) / 4, r),
            xytext=LABEL_OFFSETS[index["seed"]],
            textcoords="offset points",
            ha="left" if index["seed"] == 1 else "right",
            va="center",
        )
        label = None
    ax.set_xlim(11, 20.2)
    ax.set_xlabel("Score x at the middle of the 8 bins read")
    ax.set_ylabel("Slope of the fit (r_database), gbmr4, E. coli")


def draw_apart(ax, groups, colours):
    names, y, last = [], 0, None
    for (setting, database), indexes in groups.items():
        shared = None if setting == "protein20" else shared_fits(indexes)
        if not shared:
            continue
        if last not in (None, setting):
            y += 0.6  # a gap between alphabets
        own = times_apart([params_of(i, i["fit"]) for i in indexes], 1e-3)
        same = times_apart([params_of(i, f) for i, f in zip(indexes, shared)], 1e-3)
        first = not names
        ax.hlines(y, 1, 7, color="0.88", lw=0.3, zorder=0)
        ax.scatter(
            own,
            y,
            marker="D",
            s=14,
            color=colours["vermillion"],
            zorder=3,
        )
        ax.scatter(
            same,
            y,
            marker="o",
            s=14,
            facecolor="white",
            edgecolor=colours["blue"],
            zorder=3,
            label="all four seeds read at x 12 to 15.5" if first else None,
        )
        names.append(
            (y, f"{setting}, {database.replace('random E. coli', 'random proteins')}")
        )
        last = setting
        y += 1
    ax.set_yticks([n[0] for n in names], [n[1] for n in names])
    ax.set_ylim(y - 0.5, -0.5)
    ax.set_xscale("log")
    ax.set_xticks([1, 2, 3, 5], ["1", "2", "3", "5"])
    ax.minorticks_off()
    ax.set_xlim(0.95, 7)
    ax.set_xlabel("E-values of the four seeds, times apart at E = 0.001")


def plot(groups, output):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    import pubfig as pf

    pf.use_style()
    fig, (left, right) = pf.figure(pf.TWO_COLUMN_MM, 75, ncols=2)
    draw_slopes(left, groups[("gbmr4", "E. coli")], pf.OKABE_ITO)
    draw_apart(right, groups, pf.OKABE_ITO)
    pf.shared_legend(fig, ncol=2)
    for ax, letter in ((left, "a"), (right, "b")):
        pf.panel_label(ax, letter)
    pf.save(fig, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    make = commands.add_parser("counts")
    make.add_argument("--setting", action="append", required=True, metavar="NAME=DIR")
    for name in ("table", "halves", "plot"):
        commands.add_parser(name).add_argument("bins")
    commands.choices["plot"].add_argument("-o", "--output", required=True)
    for name in ("one-kmer", "plot-one-kmer"):
        commands.add_parser(name).add_argument(
            "--setting", action="append", required=True, metavar="NAME:KSIZE=DIR"
        )
    commands.choices["plot-one-kmer"].add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    if args.command == "counts":
        out.writerow(COLUMNS)
        out.writerows(counts_rows([s.split("=", 1) for s in args.setting]))
    elif args.command == "one-kmer":
        out.writerows(one_kmer_table([s.split("=", 1) for s in args.setting]))
    elif args.command == "plot-one-kmer":
        plot_one_kmer([s.split("=", 1) for s in args.setting], args.output)
    elif args.command == "plot":
        plot(read_bins(args.bins), args.output)
    else:
        rows = {"table": table, "halves": halves}[args.command]
        out.writerows(rows(read_bins(args.bins)))


if __name__ == "__main__":
    main()
