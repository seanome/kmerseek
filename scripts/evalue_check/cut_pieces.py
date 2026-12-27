#!/usr/bin/env python3
"""Cut long queries into short ones, to check that E-values do not depend on query length.

    python cut_pieces.py --queries ecoli.sub8.shuffled.fasta --source-queries ecoli.sub8.fasta \
        --out DIR

A protein and its pieces hold the same residues in the same order, so if short queries read
lower than long ones, the E-value formula is the reason and not the proteins. Writes into DIR:
  whole.fasta           the queries of 500 and more residues
  whole.source.fasta    the real protein each was made from
  pieces.fasta          each of them cut into pieces of 100 residues, a shorter rest dropped
  pieces.source.fasta   for each piece the whole real protein, under the piece's header
The source files are what found_over_expected.py --source-queries needs.
"""

import argparse
from pathlib import Path

from make_queries import read_fasta, write_fasta

LONG = 500
PIECE = 100


def pieces(header, sequence, size=PIECE):
    """(header, sequence) of each full piece; the headers stay different."""
    return [
        (f"piece{i // size + 1}_{header}", sequence[i : i + size])
        for i in range(0, len(sequence) - size + 1, size)
    ]


def query_files(queries, sources):
    """File name to records."""
    if [h for h, _ in queries] != [h for h, _ in sources]:
        raise ValueError("--source-queries and --queries do not list the same proteins")
    long = [(q, s) for q, s in zip(queries, sources) if len(q[1]) >= LONG]
    cut = [(piece, source) for q, (_, source) in long for piece in pieces(*q)]
    return {
        "whole.fasta": [q for q, _ in long],
        "whole.source.fasta": [s for _, s in long],
        "pieces.fasta": [piece for piece, _ in cut],
        "pieces.source.fasta": [(header, source) for (header, _), source in cut],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--queries", required=True)
    parser.add_argument("--source-queries", required=True)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    files = query_files(read_fasta(args.queries), read_fasta(args.source_queries))
    for name, records in files.items():
        write_fasta(args.out / name, records)
        print(f"{name}\t{len(records)}\t{sum(len(s) for _, s in records)}")


if __name__ == "__main__":
    main()
