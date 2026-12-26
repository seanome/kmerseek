"""Write one E. coli control with the original lengths and residue frequencies."""

from collections import Counter
from pathlib import Path
import random, sys

records = [block.splitlines() for block in Path(sys.argv[1]).read_text().split(">")[1:]]
freq = Counter("".join("".join(r[1:]) for r in records))
draw = int(sys.argv[2])
letters = sorted(freq) if draw == 2 else list(freq)
rng = random.Random(max(2, draw))
with open(sys.argv[3], "w") as out:
    for name, *lines in records:
        seq = "".join(
            rng.choices(letters, [freq[a] for a in letters], k=len("".join(lines)))
        )
        print(">" + name.split()[0], seq, sep="\n", file=out)
