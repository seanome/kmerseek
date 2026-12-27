# Counting places for the region E-value: the numbers

Chance pairs found over the number the E-values promise, for each way to count places.
[docs/evalue.md](../evalue.md#where-a-chance-region-can-start---ka-area) explains them and the
result.

| File | What it holds |
|---|---|
| `options.csv` | pairs found and found over expected: 8 alphabets, 3 counts, 9 kinds of query, 3 cutoffs, 5 groups of queries |
| `choice.csv` | the rule that picks a default, on random and shuffled queries with E. coli as the database |
| `fits.csv` | K and r_database of every fit |
| `region_lengths.csv` | mean chance region length per half-nat score bin; bins without a region are left out |
| `bcl2_places.csv` | mean length and places per score bin for BCL-2 and its first 51 residues against 25 BCL-2 family proteins, `hp_lehninger2`, k = 12; checked by the test `same_x_same_evalue` |
| `ksizes/` | `options.csv`, `choice.csv` and `fits.csv` at the smallest k at which some possible k-mer is missing from the human proteome, and from Swiss-Prot (the smallest nullomer sizes), and `protein20` at k = 6, on E. coli and yeast |
| `ksizes_uniref50/` | the same at the UniRef50 sizes of the two-class alphabets, on E. coli |
| `min_shared_kmers_1/` | `options.csv` for `protein20`, k = 5, on E. coli with `SEARCH_ARGS="--min-shared-kmers 1"`, which counts pairs that share a single k-mer too |

The first four files are at k = 5 for `protein20`, 10 for `gbmr4` and 15 for the two-class alphabets. In the
two `ksizes` folders the alphabet's name ends in its k, as in `hp_lehninger2.k19`; draw them with
`plot_area_tables.py --only-short`. Their runs have
`INDEX_ARGS="--ka-area COUNT --ka-queries 5000 --ka-reference-shuffles 5"` and the build of commit
fa50cd1. `region_lengths.csv` is left out of them for its size.

The counts, in the column `option`:

- `residues`: m x n, as in kmerseek 0.6.1. A build of commit 9bb0c9c gives search rows (sorted)
  byte-identical to those of commit 84cda78, and so are the fits' 20 columns that both write (this
  version adds three): 39 files, `protein20`, `gbmr4` and `hp_lehninger2` on both proteomes and
  their random databases, on Sherlock.
- `score-length`: `--ka-area score-length`, built at commit fa50cd1.
- `score-length, one floor`: the same with `max(1, query places x database places)`, built at
  commit 9bb0c9c. A first attempt that kmerseek does not offer; the figures leave it out.

Made with the scripts in `scripts/evalue_check/`: `run_checks.sbatch` for each alphabet, count
and database, then `area_tables.py`, then `plot_area_tables.py` for the figures.

## Long proteins cut into pieces

Shuffled E. coli proteins of 500 and more residues, searched whole and in 100-residue pieces
(`cut_pieces.sbatch`). Each entry is chance pairs found, divided by the number the E-values promise,
for the whole proteins and then for the pieces. A count that treats short queries fairly gives both
the same.

| alphabet | k | count | E ≤ 10 | E ≤ 1 |
|---|---|---|---|---|
| gbmr4 | 10 | `residues` | 0.69, 0.65 | 0.48, 0.46 |
| gbmr4 | 10 | `score-length` | 0.64, 0.79 | 0.45, 0.59 |
| hp_lehninger2 | 15 | `residues` | 0.95, 0.55 | 1.00, 0.45 |
| hp_lehninger2 | 15 | `score-length` | 0.84, 0.82 | 0.85, 0.81 |
