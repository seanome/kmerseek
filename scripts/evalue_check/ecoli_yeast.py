"""E. coli against yeast, whole proteomes, each alphabet at its minimum k-mer size.

    ecoli_yeast.py settings CHOSEN.tsv NULLOMER_KSIZES.tsv LIMITS.tsv > ecoli_yeast_settings.tsv
    ecoli_yeast.py score RUNS/ecoli_yeast SHARED OTHER_TOOLS_DIR OUT_DIR

The minimum k is the smallest k at which some possible k-mer is missing from the human proteome
(column "human"). `settings` takes the best passing setting of each alphabet at that k, which was
chosen with E. coli as the database, and adds the job limits. `score` writes

  chance_on_yeast.tsv   readings of at_each_score.py with yeast as the database, which no setting
                        was chosen on. Queries: random, shuffled and reversed E. coli proteins
  verdict.tsv           a setting passes when at most 5% of its readings (1 of 30) are above 1.25
  real_proteins.tsv     both directions, real proteins: readings of pairs that share no annotation,
                        and related pairs (a shared Pfam, InterPro, PANTHER, eggNOG or OrthoDB
                        identifier) found at E <= 1, and before one unrelated pair per query. A
                        pair counted as unrelated can still be a relative nobody has annotated.
"""

import csv
import gzip
import math
import re
import sys
from pathlib import Path

from alphabet_order import in_order
from at_each_score import COLUMNS as CHANCE_COLUMNS
from at_each_score import best_regions, has_no_fit, reading, rows_of, width
from choose_settings import LIMIT
from found_over_expected import Labels, read_labels
from make_queries import read_fasta
from other_tools import STEP, lowest_evalues
from step_average import step_of

HIGHEST = 100.0  # --max-evalue of every search
CHANCE = {
    "random on random": ("ecoli.sub8.random", "yeast.random_db"),
    "shuffled E. coli": ("ecoli.sub8.shuffled", "yeast"),
    "reversed E. coli": ("ecoli.sub8.reversed", "yeast"),
}
DIRECTIONS = (("yeast", "ecoli"), ("ecoli", "yeast"))  # queries, database
SETTING_COLUMNS = ("alphabet", "ksize", "lambda_rule", "k_from", "mask", "memory_gb", "minutes")
VERDICT_COLUMNS = ("setting", "ksize", "readings", "above_limit", "passes", "lowest", "highest")
REAL_COLUMNS = ("setting", "ksize", "queries", "database", "unrelated_above_1",
                "unrelated_below_1", "related_pairs", "related_at_1", "unrelated_at_1",
                "related_before_1_unrelated_per_query", "share_found", "list_ended_first")  # fmt: skip


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def settings(chosen, ksizes, limits):
    """One row per alphabet that has a passing setting at its minimum k."""
    minimum = {r["alphabet"]: r["human"] for r in ksizes}
    best = {r["alphabet"]: r for r in chosen
            if r["rank"] == "1" and r["passes"] == "yes" and r["ksize"] == minimum[r["alphabet"]]}  # fmt: skip
    limit = {r["alphabet"]: r for r in limits}
    for alphabet in in_order(best):
        row = {**best[alphabet], **limit[alphabet]}
        yield tuple(row[c] for c in SETTING_COLUMNS)


def verdict(readings):
    """(readings, how many above the limit, whether it passes)."""
    above = sum(r > LIMIT for r in readings)
    return len(readings), above, above <= 0.05 * len(readings)


def related_found(pairs, n_queries):
    """Related pairs ahead of one unrelated pair per query: (number, whether the list ended first).

    pairs: (E-value, related). Within a tie the unrelated pairs come first.
    """
    found = unrelated = 0
    for _, related in sorted(pairs):
        found += related
        unrelated += not related
        if unrelated == n_queries:
            return found, False
    return found, True


def real_row(regions, queries, labels, n_targets, wide):
    """The numbers of real_proteins.tsv. regions: (query, target) to (E-value, step, ...)."""
    kind = {pair: labels.classify(*pair) == "annotated" for pair in regions}
    share = labels.shares([q for q, _ in queries])
    n = len(queries)
    related_pairs = round(share["annotated"] * n * n_targets)
    unrelated = [r for p, r in regions.items() if not kind[p]]
    above, below = (reading(unrelated, n * share["unannotated"], *ends)[1]
                    for ends in ((1, math.exp(wide)), (math.exp(-wide), 1)))  # fmt: skip
    found, ended = related_found([(r[0], kind[p]) for p, r in regions.items()], n)
    at_1 = [kind[p] for p, r in regions.items() if r[0] <= 1]
    return (f"{above:.4f}", f"{below:.4f}", related_pairs, sum(at_1), len(at_1) - sum(at_1), found,
            f"{found / related_pairs:.5f}", "yes" if ended else "no")  # fmt: skip


def kmerseek_regions(base):
    """(regions of every pair, width of the E-value ranges) of one search."""
    log = Path(f"{base}.log").read_text()
    r_database = float(re.search(r"r_database ([\d.]+)", log).group(1))
    csv.field_size_limit(sys.maxsize)
    with gzip.open(f"{base}.hits.csv.gz", "rt", newline="") as handle:
        return best_regions(csv.DictReader(handle), r_database, HIGHEST), width(step_of(log))


def ksize_of(folder):
    return re.search(r"^KSIZE=(\d+)$", (folder / "settings.txt").read_text(), re.M).group(1)


def whole_gzip(path):
    """Whether a packed file is there and complete; a running job may still be writing it."""
    try:
        with gzip.open(path) as handle:
            while handle.read(1 << 20):
                pass
    except (OSError, EOFError):
        return False
    return True


def problem(folder):
    """Why a setting cannot be scored, or None."""
    wanted = [f"{q}.on.{d}" for q, d in CHANCE.values()]
    wanted += [f"{q}.sub8.on.{d}" for q, d in DIRECTIONS]
    for name in wanted:
        if not whole_gzip(folder / f"{name}.hits.csv.gz"):
            return f"not finished, no complete {name}"
    if any(has_no_fit((folder / f"{w}.log").read_text()) for w in wanted):
        return "K could not be fitted"
    return None


def write(path, columns, rows):
    with open(path, "w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(columns)
        out.writerows(rows)


def score(runs, shared, other_tools, out_dir):
    queries = Path(shared) / "queries"
    names = {q for q, _ in CHANCE.values()} | {"ecoli", "yeast", "ecoli.sub8", "yeast.sub8"}
    fasta = {name: read_fasta(queries / f"{name}.fasta") for name in names}
    label = {s: read_labels(Path(shared) / "uniprot" / f"{s}.labels.tsv") for s in ("ecoli", "yeast")}
    labels = {(q, d): Labels(label[q], label[d], [h for h, _ in fasta[d]]) for q, d in DIRECTIONS}
    folders = {f.name.split(".")[0]: f for f in Path(runs).iterdir() if (f / "settings.txt").exists()}
    chance, verdicts, real = [], [], []
    for alphabet in in_order(folders):
        folder = folders[alphabet]
        name, k = folder.name, ksize_of(folder)
        if why := problem(folder):
            print(f"left out, {why}: {name}", file=sys.stderr)
            continue
        rows = [(name, kind, *row) for kind, (q, d) in CHANCE.items()
                for row in rows_of(folder / f"{q}.on.{d}", fasta[q], frozenset())]  # fmt: skip
        chance += rows
        values = [float(r[CHANCE_COLUMNS.index("reading")]) for r in rows]
        pooled = [v for r, v in zip(rows, values) if r[CHANCE_COLUMNS.index("group")] == "pooled"]
        n, above, ok = verdict(values)
        verdicts.append((name, k, n, above, "yes" if ok else "no", min(pooled), max(pooled)))
        for q, d in DIRECTIONS:
            regions, wide = kmerseek_regions(folder / f"{q}.sub8.on.{d}")
            numbers = real_row(regions, fasta[f"{q}.sub8"], labels[q, d], len(fasta[d]), wide)
            real.append((name, k, q, d, *numbers))
    for tool in ("mmseqs2", "diamond"):
        for q, d in DIRECTIONS:
            hits = Path(other_tools) / f"{tool}.{q}.on.{d}.tsv"
            if not hits.exists():
                print(f"left out, no {hits.name}", file=sys.stderr)
                continue
            lowest = lowest_evalues(hits, fasta[f"{q}.sub8"], fasta[d])
            regions = {p: (e, STEP) for p, e in lowest.items() if e <= HIGHEST}
            numbers = real_row(regions, fasta[f"{q}.sub8"], labels[q, d], len(fasta[d]), width(STEP))
            real.append((tool, "", q, d, *numbers))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    write(out / "chance_on_yeast.tsv", CHANCE_COLUMNS, chance)
    write(out / "verdict.tsv", VERDICT_COLUMNS, verdicts)
    write(out / "real_proteins.tsv", REAL_COLUMNS, real)
    print(f"{len(verdicts)} settings scored, {sum(v[4] == 'yes' for v in verdicts)} pass")


if __name__ == "__main__":
    if sys.argv[1] == "settings":
        table = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        table.writerows(settings(*map(read_tsv, sys.argv[2:])))
    else:
        score(*sys.argv[2:])
