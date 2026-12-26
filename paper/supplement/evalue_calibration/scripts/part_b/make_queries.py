#!/usr/bin/env python3
"""Make the query files and the random database of Part B.

    python make_queries.py --shuffler shuffle_fasta_2mer.py --out DIR ecoli.fasta yeast.fasta

Writes into DIR (every 8th protein is records 1, 9, 17, ... in file order):
  ecoli.fasta, yeast.fasta      the proteomes, copied
  ecoli.sub8.fasta, yeast.sub8.fasta
  yeast_shuffled.whole.fasta    every yeast protein shuffled, keeping how often each pair of
                                neighbours occurs (the repository's shuffle_fasta_2mer.py, seed 1)
  yeast_shuffled.sub8.fasta     every 8th record of that file
  ecoli_random.sub8.fasta       each protein replaced by one of the same length, residues drawn
                                one by one from the whole proteome's frequencies (seed 1)
  ecoli_random.fasta            the whole proteome made random the same way (seed 2)
"""

import argparse
import random
import subprocess
import sys
from collections import Counter
from pathlib import Path

SHUFFLE_SEED = 1
QUERY_SEED = 1
DATABASE_SEED = 2
EVERY = 8


def read_fasta(path):
    """Records of a FASTA file as (header without '>', sequence)."""
    records = []
    for block in ("\n" + Path(path).read_text()).split("\n>")[1:]:
        header, _, body = block.partition("\n")
        records.append((header.strip(), "".join(body.split())))
    return records


def write_fasta(path, records, source):
    """Write records after checking them against the records they were made from."""
    sizes = [(len(r), sum(len(s) for _, s in r)) for r in (records, source)]
    if sizes[0] != sizes[1]:
        raise ValueError(f"{path}: {sizes[0]} records and residues, source has {sizes[1]}")
    with open(path, "w") as out:
        out.writelines(f">{h}\n{s}\n" for h, s in records)
    print(f"{Path(path).name}\t{sizes[0][0]} records\t{sizes[0][1]} residues")


def randomized(records, proteome, seed):
    counts = Counter("".join(s for _, s in proteome))
    residues = sorted(counts)
    weights = [counts[r] for r in residues]
    rng = random.Random(seed)
    return [(h, "".join(rng.choices(residues, weights, k=len(s)))) for h, s in records]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("ecoli", type=Path)
    parser.add_argument("yeast", type=Path)
    parser.add_argument("--shuffler", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ecoli, yeast = read_fasta(args.ecoli), read_fasta(args.yeast)

    whole = args.out / "yeast_shuffled.whole.fasta"
    subprocess.run(
        [sys.executable, args.shuffler, args.yeast, "-n", "1",
         "--seed", str(SHUFFLE_SEED), "-o", whole],
        check=True,
    )
    shuffled = read_fasta(whole)
    if any(Counter(a) != Counter(b) for (_, a), (_, b) in zip(shuffled, yeast)):
        raise ValueError("a shuffled protein does not hold its source's residues")

    made = {
        "ecoli": (ecoli, ecoli),
        "yeast": (yeast, yeast),
        "ecoli.sub8": (ecoli[::EVERY], ecoli[::EVERY]),
        "yeast.sub8": (yeast[::EVERY], yeast[::EVERY]),
        "yeast_shuffled.sub8": (shuffled[::EVERY], yeast[::EVERY]),
        "ecoli_random.sub8": (
            randomized(ecoli[::EVERY], ecoli, QUERY_SEED), ecoli[::EVERY]),
        "ecoli_random": (randomized(ecoli, ecoli, DATABASE_SEED), ecoli),
    }
    for name, (records, source) in made.items():
        write_fasta(args.out / f"{name}.fasta", records, source)


if __name__ == "__main__":
    main()
