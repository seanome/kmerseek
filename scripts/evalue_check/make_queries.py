#!/usr/bin/env python3
"""Make the query sets and the random databases that the E-value checks search.

    python make_queries.py --out DIR ecoli.fasta yeast.fasta

For each proteome NAME.fasta, writes into DIR:
  NAME.fasta                 the proteome, copied
  NAME.sub8.fasta            every 8th protein: records 1, 9, 17, ... in file order
  NAME.sub8.shuffled.fasta   each protein of sub8 with its residues in random order
  NAME.sub8.random.fasta     each protein of sub8 replaced by one of the same length, its
                             residues drawn one by one from the whole proteome's frequencies
  NAME.sub8.reversed.fasta   each protein of sub8 back to front
  NAME.random_db.fasta       the whole proteome made random the same way, a database
  NAME.random_x3.fasta       the whole proteome made random three more times, the queries of
                             closed_form_control.sbatch when it needs more pairs
Every record keeps its source protein's header, so a search row names the source protein.
"""

import argparse
import random
from collections import Counter
from pathlib import Path

QUERY_SEED = 1
DATABASE_SEED = 2
CONTROL_SEEDS = (3, 4, 5)  # not 1 or 2: sets drawn from one seed share sequence
EVERY = 8


def read_fasta(path):
    """Records of a FASTA file as (header without '>', sequence)."""
    records = []
    for block in ("\n" + Path(path).read_text()).split("\n>")[1:]:
        header, _, body = block.partition("\n")
        records.append((header.strip(), "".join(body.split())))
    return records


def write_fasta(path, records):
    with open(path, "w") as out:
        out.writelines(f">{header}\n{sequence}\n" for header, sequence in records)


def shuffled(records, seed):
    rng = random.Random(seed)
    return [(h, "".join(rng.sample(s, len(s)))) for h, s in records]


def randomized(records, proteome, seed):
    """Same headers and lengths, residues drawn from the proteome's residue frequencies."""
    counts = Counter("".join(s for _, s in proteome))
    residues = sorted(counts)
    weights = [counts[r] for r in residues]
    rng = random.Random(seed)
    return [(h, "".join(rng.choices(residues, weights, k=len(s)))) for h, s in records]


def reverse(records):
    return [(h, s[::-1]) for h, s in records]


def random_copies(proteome, seeds):
    """The proteome made random once per seed. The seed is added to each name, so no two match."""
    return [
        (f"seed{seed}_{header}", sequence)
        for seed in seeds
        for header, sequence in randomized(proteome, proteome, seed)
    ]


def query_sets(proteome):
    """File name ending to records, for one proteome."""
    sub8 = proteome[::EVERY]
    return {
        "": proteome,
        ".sub8": sub8,
        ".sub8.shuffled": shuffled(sub8, QUERY_SEED),
        ".sub8.random": randomized(sub8, proteome, QUERY_SEED),
        ".sub8.reversed": reverse(sub8),
        ".random_db": randomized(proteome, proteome, DATABASE_SEED),
        ".random_x3": random_copies(proteome, CONTROL_SEEDS),
    }


def check_same_size(made, source):
    """Every output has the record count and the total length of its input."""
    sizes = [(len(r), sum(len(s) for _, s in r)) for r in (made, source)]
    if sizes[0] != sizes[1]:
        raise ValueError(f"records and residues changed: {sizes[1]} to {sizes[0]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("proteomes", nargs="+", type=Path, metavar="NAME.fasta")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for path in args.proteomes:
        proteome = read_fasta(path)
        for ending, records in query_sets(proteome).items():
            source = proteome[::EVERY] if ending.startswith(".sub8") else proteome
            if ending == ".random_x3":
                source = proteome * len(CONTROL_SEEDS)
            check_same_size(records, source)
            out = args.out / f"{path.stem}{ending}.fasta"
            write_fasta(out, records)
            print(f"{out.name}\t{len(records)}\t{sum(len(s) for _, s in records)}")


if __name__ == "__main__":
    main()
