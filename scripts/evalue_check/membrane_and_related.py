#!/usr/bin/env python3
"""Two counts for the mask experiment: transmembrane residues that SEG hides, and related
pairs that a search finds.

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
"""

import argparse
import csv
import gzip
import math
import re
import sys
from collections import Counter

from found_over_expected import accession, lowest_evalues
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
    """One flag per residue from UniProt's 'TRANSMEM 5..25; /note=...; TRANSMEM ...'."""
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
        with gzip.open(path, "rt", newline="") as f:
            lowest = lowest_evalues(csv.DictReader(f))
        found = {pair for pair, evalue in lowest.items() if evalue <= CUTOFF}
        for kind, wanted in pairs.items():
            out.writerow((option, kind, len(wanted), len(wanted & found)))


if __name__ == "__main__":
    main()
