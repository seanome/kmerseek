# Counting places for the region E-value: the numbers

Chance pairs found over the number the E-values promise, for `--ka-area residues` and
`--ka-area score-length`. [docs/evalue.md](../evalue.md#where-a-chance-region-can-start---ka-area)
explains the two counts and the result.

| File | What it holds |
|---|---|
| `before_after.csv` | kmerseek 0.6.1 against this version's default count for `hp_lehninger2` k = 15, `gbmr4` k = 10 and `protein20` k = 5, on E. coli and yeast |
| `options.csv` | both counts for the same three |
| `fits.csv` | K and r_database of every fit |
| `region_lengths.csv` | mean chance region length per half-nat score bin, `score-length` fits; bins without a region are left out |
| `other_hp/` | the last three files for the five other two-class `hp_` alphabets, k = 15, E. coli only |

With `--ka-area residues` this version's search rows (sorted) and fits are byte-identical to
those of commit 84cda78 (0.6.1): 39 files, the three alphabets on both proteomes and their random
databases, on Sherlock.

Made with the scripts in `scripts/evalue_check/`: `run_checks.sbatch` for each alphabet, count
and database, then `area_tables.py`, then `plot_area_tables.py` for the figures.
