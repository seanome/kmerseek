# Does fitting on 1,000 proteins instead of 200 give better E-values?

`kmerseek index` fits K and r_database on `--ka-queries` database proteins, 200 by default.
Which 200 are drawn changes the E-values. This test fits on 200 and on 1,000 and compares.

**No, the default stays at 200.** On E. coli 1,000 proteins gave steadier E-values for all three
alphabets tested, but moved two of them further from right. On yeast it made almost no
difference.

![Chance pairs found over promised for three draws of 200 and of 1,000 fitted proteins, and against the lowest score fitted](../../images/ka_queries_200_vs_1000_ecoli_yeast.png)

**a, b**: each mark is one draw of fitted proteins. **c to e**: the E. coli draws again, against the
lowest score its line was fitted to.

## Plan, written before any result

- Alphabets, each at the k from which UniRef50 no longer holds every possible k-mer, or for
  `hp_lehninger2` the human proteome: `funcgroups8` k = 8, `hp_lehninger2` k = 19, `gbmr4` k = 10.
- Three draws each (`--ka-seed` 1, 2, 3), everything else at the defaults of PR 193
  (commit 4035268). All 18 runs use that one binary.
- Choose on E. coli and random E. coli. Run yeast once, afterwards.
- A reading is chance pairs found divided by pairs promised, for all query lengths together,
  per search and per E-value cutoff (10, 1, 0.1). 1 is right.

Raise the default only if all three hold on E. coli and random E. coli:

1. The draws move closer together: for each alphabet, the median over its readings of
   (highest draw minus lowest draw) is smaller with 1,000.
2. The readings do not move away from 1: for each alphabet, the mean distance from 1 grows by
   no more than 0.05.
3. No average of three draws goes from 1.25 or below to above 1.25.

If they hold for some alphabets only, the default stays and those alphabets are reported.
Three draws give a rough spread, so a small difference in spread is not evidence.

## Results

A median spread near 0 means the draws agree. A mean distance from 1 of 0 would be right.

| alphabet, k | database | readings | median spread, 200 | 1,000 | mean distance from 1, 200 | 1,000 | checks 1, 2, 3 |
|---|---|---|---|---|---|---|---|
| `funcgroups8`, 8 | E. coli | 15 | 0.601 | 0.066 | 0.556 | 0.783 | yes, **no**, yes |
| `gbmr4`, 10 | E. coli | 15 | 0.360 | 0.119 | 0.334 | 0.203 | yes, yes, yes |
| `hp_lehninger2`, 19 | E. coli | 15 | 0.159 | 0.080 | 0.248 | 0.326 | yes, **no**, yes |
| `funcgroups8`, 8 | yeast | 12 | 0.115 | 0.124 | 0.378 | 0.375 | not used to decide |
| `gbmr4`, 10 | yeast | 12 | 0.047 | 0.036 | 0.316 | 0.329 | not used to decide |
| `hp_lehninger2`, 19 | yeast | 12 | 0.089 | 0.066 | 0.409 | 0.396 | not used to decide |

Each database stands for itself and its random copy.

## Why more proteins did not help

The scores the line is fitted to seem to matter more than the number of proteins. This is read off
the same runs, not tested by changing the scores.

- `funcgroups8` on E. coli: the higher the lowest score fitted, the closer to 1, for either number
  of proteins (panel c). One matching 8-mer scores about 11.8. Only one of the six fits starts above
  that, at 12.0, and it is the best one, with 200 proteins. PR 190 describes this problem.
- `gbmr4` on E. coli: two of the 200-protein fits start at 16.5 and are the furthest from 1. No
  1,000-protein fit starts above 12.
- `hp_lehninger2` on E. coli: the 1,000-protein fits start higher, at 13 to 14.5 instead of 12 to
  12.5. Related proteins may bend the line there.

## Limits

- Three alphabets, three draws, two small proteomes, `--scaled 1`.
- 1,000 is almost a quarter of E. coli's 4,403 proteins, so its draws share proteins. Part of the
  smaller spread comes from that.
- Whole jobs, searches included, took 1.2 to 2.9 times as long with 1,000.

## Files

- `ecoli/`, `yeast/`: `readings.tsv` has every reading with its three draws, `fits.tsv` every line
  and the scores it was fitted to.
- `results.tar.xz`: what `scripts/evalue_check/run_checks.sbatch` wrote, without the hit lists. Each
  run had `INDEX_ARGS="--ka-queries N --ka-seed D"`.

```bash
mkdir -p results && tar xJf docs/validation/ka_queries/results.tar.xz -C results
python scripts/evalue_check/ka_queries_tables.py results --out docs/validation/ka_queries/ecoli
python scripts/evalue_check/ka_queries_tables.py results --out docs/validation/ka_queries/yeast \
    --databases yeast yeast.random_db
python scripts/evalue_check/plot_ka_queries.py docs/validation/ka_queries \
    --out docs/images/ka_queries_200_vs_1000_ecoli_yeast
```
