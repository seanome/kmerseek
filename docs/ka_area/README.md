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

The counts, in the column `option`:

- `residues`: m x n, as in kmerseek 0.6.1. Search rows (sorted) and fits are byte-identical to
  those of commit 84cda78: 39 files, `hp_lehninger2`, `gbmr4` and `protein20` on both proteomes and
  their random databases, on Sherlock.
- `score-length`: `--ka-area score-length`, built at commit fa50cd1.
- `score-length, one floor`: the same with `max(1, query places x database places)`, built at
  commit 9bb0c9c. Not in kmerseek.

Made with the scripts in `scripts/evalue_check/`: `run_checks.sbatch` for each alphabet, count
and database, then `area_tables.py`, then `plot_area_tables.py` for the figures.
