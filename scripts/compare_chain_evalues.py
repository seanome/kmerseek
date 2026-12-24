#!/usr/bin/env python3
"""Compare the chained searches of two kmerseek builds, written by
scripts/chain_evalue_check.sbatch: which chains' E-values changed and by how much, which
chains only one build makes, and which pairs cross E = 10 or E = 0.001.

Reads <folder>/<alphabet>.k<k>.<old|new>.<nochain|chain30|chain100>.csv and writes
  chains.tsv   every chained row of either build, with both E-values (empty: not made)
  pairs.tsv    every pair whose lowest E-value or number of rows differs between the builds
  summary.tsv  counts per alphabet, chaining setting and pair kind
Exits non-zero, after writing them, when the searches without chaining differ between the
builds, when a build makes no chains at a setting, when a row that is not a chain differs from
the search without chaining, or when chaining raises a pair's lowest E-value in either build.
It does not check that the chains' E-values are right; scripts/check_weak_chains.py does.

Standard library only, so that it runs on a cluster without an environment.

Usage: compare_chain_evalues.py <folder>
"""

import csv
import filecmp
import math
import statistics
import sys

ALPHABETS = [("hp_lehninger2", 15), ("gbmr4", 10), ("protein20", 5)]
MODES = ("chain30", "chain100")
CUTOFFS = (10.0, 1e-3)
PAIR = ("query_name", "target_name")
SPAN = ("region_start", "region_end", "target_start", "target_end", "region_n_chained")
NOT_FOUND = (math.inf, 0)


def read(path):
    """(lowest E-value and number of rows by pair, E-value by chained row, the rows that are
    not chains)."""
    pairs, chains, single = {}, {}, set()
    with open(path) as f:
        for row in csv.DictReader(f):
            pair = tuple(row[c] for c in PAIR)
            e = float(row["region_evalue"]) if row["region_evalue"] else math.inf
            lowest, n_rows = pairs.get(pair, NOT_FOUND)
            pairs[pair] = (min(lowest, e), n_rows + 1)
            if int(row["region_n_chained"]) > 1:
                key = pair + tuple(int(row[c]) for c in SPAN)
                assert key not in chains, f"two chained rows with one span: {key}"
                chains[key] = e
            else:
                single.add("\t".join(row.values()))
    return pairs, chains, single


def kind(pair):
    return "shuffle" if "_shuffle" in pair[1] else "real"


def summarise(setting, pair_kind, plain, old, new):
    """One row of summary.tsv, for the pairs of one kind."""
    (old_pairs, old_chains, _), (new_pairs, new_chains, _) = old, new
    pairs = [
        p for p in set(old_pairs) | set(new_pairs) | set(plain) if kind(p) == pair_kind
    ]
    chains = [c for c in set(old_chains) | set(new_chains) if kind(c[:2]) == pair_kind]
    both = [c for c in chains if c in old_chains and c in new_chains]
    ratios = [new_chains[c] / old_chains[c] for c in both if old_chains[c] > 0]
    row = {
        **setting,
        "kind": pair_kind,
        "pairs": len(pairs),
        "chains_in_both": len(both),
        "chains_only_old": sum(c not in new_chains for c in chains),
        "chains_only_new": sum(c not in old_chains for c in chains),
        "evalue_lower": sum(r < 1 for r in ratios),
        "evalue_higher": sum(r > 1 for r in ratios),
        "new_over_old_min": min(ratios, default=""),
        "new_over_old_median": statistics.median(ratios) if ratios else "",
        "new_over_old_max": max(ratios, default=""),
    }
    for cutoff in CUTOFFS:
        was = {p for p in pairs if old_pairs.get(p, NOT_FOUND)[0] <= cutoff}
        now = {p for p in pairs if new_pairs.get(p, NOT_FOUND)[0] <= cutoff}
        row[f"pairs_e{cutoff:g}_old"] = len(was)
        row[f"pairs_e{cutoff:g}_new"] = len(now)
        row[f"pairs_e{cutoff:g}_gained"] = len(now - was)
        row[f"pairs_e{cutoff:g}_lost"] = len(was - now)
    row["chaining_raised_lowest_e"] = sum(
        max(old_pairs.get(p, NOT_FOUND)[0], new_pairs.get(p, NOT_FOUND)[0])
        > plain.get(p, NOT_FOUND)[0]
        for p in pairs
    )
    return row


def write(path, rows, columns):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(folder):
    summary, pair_rows, chain_rows, failures = [], [], [], []
    for alphabet, k in ALPHABETS:
        base = f"{folder}/{alphabet}.k{k}"
        plain_csvs = f"{base}.old.nochain.csv", f"{base}.new.nochain.csv"
        if not filecmp.cmp(*plain_csvs, shallow=False):
            failures.append(f"{alphabet} k{k}: the searches without chaining differ")
        plain, _, plain_rows = read(plain_csvs[1])
        for mode in MODES:
            setting = {"alphabet": alphabet, "k": k, "mode": mode}
            old, new = read(f"{base}.old.{mode}.csv"), read(f"{base}.new.{mode}.csv")
            if not old[1] or not new[1]:
                failures.append(f"{alphabet} k{k} {mode}: a build made no chains")
            if not (old[2] <= plain_rows and new[2] <= plain_rows):
                failures.append(
                    f"{alphabet} k{k} {mode}: a row that is not a chain differs from the "
                    "search without chaining"
                )
            for pair_kind in ("real", "shuffle"):
                row = summarise(setting, pair_kind, plain, old, new)
                summary.append(row)
                if row["chaining_raised_lowest_e"]:
                    failures.append(
                        f"{alphabet} k{k} {mode}: chaining raised a lowest E-value"
                    )
            for key in sorted(set(old[1]) | set(new[1])):
                evalues = {"e_old": old[1].get(key, ""), "e_new": new[1].get(key, "")}
                chain_rows.append({**setting, **dict(zip(PAIR + SPAN, key)), **evalues})
            for pair in sorted(set(old[0]) | set(new[0])):
                before, after = old[0].get(pair, NOT_FOUND), new[0].get(pair, NOT_FOUND)
                if before != after:
                    pair_rows.append(
                        {
                            **setting,
                            **dict(zip(PAIR, pair)),
                            "kind": kind(pair),
                            "e_nochain": plain.get(pair, NOT_FOUND)[0],
                            "e_old": before[0],
                            "e_new": after[0],
                            "rows_old": before[1],
                            "rows_new": after[1],
                        }
                    )
    setting_columns = ["alphabet", "k", "mode"]
    write(f"{folder}/summary.tsv", summary, list(summary[0]))
    write(
        f"{folder}/chains.tsv",
        chain_rows,
        [*setting_columns, *PAIR, *SPAN, "e_old", "e_new"],
    )
    pair_columns = ["kind", "e_nochain", "e_old", "e_new", "rows_old", "rows_new"]
    write(f"{folder}/pairs.tsv", pair_rows, [*setting_columns, *PAIR, *pair_columns])
    for row in summary:
        print("\n".join(f"{name}\t{value}" for name, value in row.items()), end="\n\n")
    if failures:
        sys.exit("CHECK FAILED:\n" + "\n".join(failures))
    print(
        "check passed: no difference without chaining or in rows that are not chains, no "
        "lowest E-value raised by chaining. This does not check that the new chained E-values "
        "are right: run scripts/check_weak_chains.py for that."
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
