"""Run in a working directory containing ecoli.fasta and yeast.fasta."""

from collections import Counter
from pathlib import Path
import random, subprocess, sys


def read(path):
    records = []
    for line in open(path):
        if line.startswith(">"):
            records.append([line.split()[0][1:], ""])
        else:
            records[-1][1] += line.strip()
    assert len(set(n for n, s in records)) == len(records)
    return records


def write(name, records, seed=None):
    rng = random.Random(seed)
    with open(name + ".fasta", "w") as out:
        for n, s in records:
            if seed is not None:
                s = "".join(
                    rng.choices(list(freq), weights=list(freq.values()), k=len(s))
                )
            print(">" + n, s, sep="\n", file=out)
    assert [len(s) for n, s in read(name + ".fasta")] == [len(s) for n, s in records]


if __name__ == "__main__":
    e, y = map(read, ["ecoli.fasta", "yeast.fasta"])
    assert (len(e), len(y), len(e[::8]), len(y[::8])) == (4403, 6067, 551, 759)
    freq = Counter("".join(s for n, s in e))
    write("ecoli.sub8", e[::8])
    write("yeast.sub8", y[::8])
    write("ecoli_random.sub8", e[::8], 1)
    write("ecoli_random", e, 2)
    output = "yeast_shuffled.sub8.fasta"
    subprocess.run(
        [
            sys.executable,
            Path(__file__).resolve().parents[5] / "shuffle_fasta_2mer.py",
            "yeast.sub8.fasta",
            "-n",
            "1",
            "--seed",
            "1",
            "-o",
            output,
        ],
        check=True,
    )
    for (_, a), (_, b) in zip(y[::8], read(output), strict=True):
        assert len(a) == len(b) and Counter(zip(a, a[1:])) == Counter(zip(b, b[1:]))
