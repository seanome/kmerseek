#!/usr/bin/env python3
"""Counts for the mask experiment: transmembrane residues that SEG hides, related pairs that a
search finds, and what the length of membrane proteins does to the pairs expected.

    python membrane_and_related.py masked --fasta ecoli.fasta --labels ecoli.labels.tsv
    python membrane_and_related.py related --queries yeast.sub8.fasta --database ecoli.fasta \
        --query-labels yeast.labels.tsv --target-labels ecoli.labels.tsv A=A.hits.csv.gz ...

masked: the share of residues inside UniProt transmembrane features that `kmerseek search
--seg-mask` hides, and the same share for all other residues. A protein whose sequence is
shorter than a feature's end is an error.

related: query-target pairs in one PANTHER family, and in one PANTHER subfamily, and how many of
them each search finds at region_evalue <= 10. UniProt 2026_04 lists no KEGG Orthology, and the
eggNOG and OrthoDB groups it lists are bacterial for E. coli and eukaryotic for yeast, so no
yeast protein shares one with an E. coli protein. PANTHER subfamilies group orthologs.

    python membrane_and_related.py weighted --queries yeast.sub8.fasta --database ecoli.fasta \
        --query-labels yeast.labels.tsv --target-labels ecoli.labels.tsv
    python membrane_and_related.py targets --database ecoli.fasta --labels ecoli.labels.tsv \
        --hits ecoli.sub8.random.on.ecoli.random_db.hits.csv.gz

weighted: the membrane pairs without a shared annotation expected at E <= 1, with each target
counted once (found_over_expected.py does this) and counted by its residues.

targets: of the pairs found in the random database at E <= 10, the share whose target stands in
for a membrane protein. It has that protein's length and name, but no membrane. Compare with the
membrane proteins' share of all proteins and of all residues.
"""

import argparse
import csv
import gzip
import math
import re
import sys
from collections import Counter

from found_over_expected import (
    GROUPS,
    Labels,
    accession,
    length_group,
    lowest_evalues,
    read_labels,
)
from make_queries import read_fasta

# The settings of `seg_mask` in src/rust/seg.rs.
SEG_WINDOW, SEG_LOCUT, SEG_HICUT = 12, 2.2, 2.5
CUTOFF = 10.0


def entropy(window):
    n = len(window)
    counts = Counter(window).values()
    return max(math.log2(n) - sum(c * math.log2(c) for c in counts) / n, 0.0)


def seg_mask(sequence):
    """One flag per residue, True where `seg_mask` of src/rust/seg.rs masks it."""
    sequence = sequence.upper()
    mask = [False] * len(sequence)
    # 1e-9: the Rust code updates the entropy window by window, so a window that sits exactly
    # on a cutoff can differ in the last bits.
    starts = range(len(sequence) - SEG_WINDOW + 1)
    entropies = [entropy(sequence[i : i + SEG_WINDOW]) for i in starts]
    first = 0
    while first < len(entropies):
        end = first
        while end < len(entropies) and entropies[end] <= SEG_HICUT + 1e-9:
            end += 1
        if any(h <= SEG_LOCUT + 1e-9 for h in entropies[first:end]):
            stop = end - 1 + SEG_WINDOW
            mask[first:stop] = [True] * (stop - first)
        first = end + 1
    return mask


def transmembrane(features, length):
    """One flag per residue from UniProt's 'TRANSMEM 5..25; /note=...; TRANSMEM ...'.

    A feature with an unknown end ('1..?', one protein in yeast, P32897) is left out."""
    inside = [False] * length
    for start, end in re.findall(r"TRANSMEM <?(\d+)\.\.>?(\d+)", features):
        start, end = int(start) - 1, int(end)
        if end > length:
            raise ValueError(f"feature ends at {end} in a protein of {length} residues")
        inside[start:end] = [True] * (end - start)
    return inside


def read_column(path, *columns):
    with open(path, newline="") as f:
        return {
            r["Entry"]: tuple(r[c] for c in columns)
            for r in csv.DictReader(f, delimiter="\t")
        }


def masked_shares(proteins, features):
    """(residues, masked residues) inside transmembrane features, and outside them."""
    counts = Counter()
    for name, sequence in proteins:
        inside = transmembrane(features[accession(name)][0], len(sequence))
        counts.update(zip(inside, seg_mask(sequence)))
    return {
        where: (counts[where, True] + counts[where, False], counts[where, True])
        for where in (True, False)
    }


def panther_ids(labels, names, subfamily):
    """Header to its PANTHER families (PTHR11811) or subfamilies (PTHR11811:SF5)."""
    return {
        name: {
            i
            for i in labels[accession(name)][0].split(";")
            if i and (":SF" in i) == subfamily
        }
        for name in names
    }


def related_pairs(query_ids, target_ids):
    """Query-target pairs that share an identifier."""
    holders = {}
    for target, ids in target_ids.items():
        for i in ids:
            holders.setdefault(i, []).append(target)
    return {
        (query, target)
        for query, ids in query_ids.items()
        for i in ids
        for target in holders.get(i, ())
    }


def weighted_expected(queries, targets, query_labels, target_labels):
    """Query-length group to membrane pairs expected at E <= 1, by proteins and by residues."""
    length = {name: len(sequence) for name, sequence in targets}
    labels = Labels(query_labels, target_labels, list(length))
    expected = {group: [0.0, 0.0] for group in GROUPS}
    for name, sequence in queries:
        ids, membrane = query_labels[accession(name)]
        if not membrane:
            continue
        far = [t for t in labels.membrane if not ids & labels.targets[t][0]]
        for group in ("pooled", length_group(len(sequence))):
            expected[group][0] += len(far) / len(length)
            expected[group][1] += sum(length[t] for t in far) / sum(length.values())
    return expected


def read_hits(path):
    with gzip.open(path, "rt", newline="") as f:
        lowest = lowest_evalues(csv.DictReader(f))
    return {pair for pair, evalue in lowest.items() if evalue <= CUTOFF}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    masked = commands.add_parser("masked")
    masked.add_argument("--fasta", required=True)
    masked.add_argument("--labels", required=True)
    related = commands.add_parser("related")
    for flag in ("--queries", "--database", "--query-labels", "--target-labels"):
        related.add_argument(flag, required=True)
    related.add_argument("hits", nargs="+", metavar="OPTION=HITS.csv.gz")
    weighted = commands.add_parser("weighted")
    for flag in ("--queries", "--database", "--query-labels", "--target-labels"):
        weighted.add_argument(flag, required=True)
    on_targets = commands.add_parser("targets")
    for flag in ("--database", "--labels", "--hits"):
        on_targets.add_argument(flag, required=True)
    args = parser.parse_args()
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")

    if args.command == "masked":
        out.writerow(("residues", "count", "masked", "share_masked"))
        shares = masked_shares(
            read_fasta(args.fasta), read_column(args.labels, "Transmembrane")
        )
        for inside, (n, hidden) in shares.items():
            where = "transmembrane" if inside else "other"
            out.writerow((where, n, hidden, f"{hidden / n:.4f}"))
        return

    csv.field_size_limit(sys.maxsize)
    if args.command == "weighted":
        out.writerow(("group", "expected_by_proteins", "expected_by_residues"))
        labels = read_labels(args.query_labels), read_labels(args.target_labels)
        expected = weighted_expected(
            read_fasta(args.queries), read_fasta(args.database), *labels
        )
        for group, values in expected.items():
            out.writerow((group, *(f"{v:.3f}" for v in values)))
        return
    if args.command == "targets":
        labels = read_labels(args.labels)
        length = {name: len(s) for name, s in read_fasta(args.database)}
        membrane = {name for name in length if labels[accession(name)][1]}
        found = [target for _, target in read_hits(args.hits)]
        out.writerow(("share_of", "share_on_membrane_proteins"))
        out.writerow(("pairs", f"{sum(t in membrane for t in found) / len(found):.4f}"))
        out.writerow(("proteins", f"{len(membrane) / len(length):.4f}"))
        residues = sum(length[t] for t in membrane) / sum(length.values())
        out.writerow(("residues", f"{residues:.4f}"))
        return
    names = [h for h, _ in read_fasta(args.queries)]
    targets = [h for h, _ in read_fasta(args.database)]
    query_labels = read_column(args.query_labels, "PANTHER")
    target_labels = read_column(args.target_labels, "PANTHER")
    pairs = {
        kind: related_pairs(
            panther_ids(query_labels, names, subfamily),
            panther_ids(target_labels, targets, subfamily),
        )
        for kind, subfamily in (("family", False), ("subfamily", True))
    }
    out.writerow(("option", "panther", "related_pairs", "found"))
    for item in args.hits:
        option, _, path = item.partition("=")
        found = read_hits(path)
        for kind, wanted in pairs.items():
            out.writerow((option, kind, len(wanted), len(wanted & found)))


if __name__ == "__main__":
    main()
