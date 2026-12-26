# How much the E-value fit moves with the proteins drawn for it

`kmerseek index` fits K and r_database on 200 proteins drawn from the database. These tables
fit three settings (HP k = 15, gbmr4 k = 10, protein20 k = 5) on E. coli, yeast and a random
copy of E. coli, each with `--ka-seed` 1 to 4, and once more on two halves of each draw.

| File | One row is |
|---|---|
| `fits.tsv` | one index: the fit on all proteins, on each half, and whether it warned |
| `warned.tsv` | one setting and database: how many of the four seeds warned |
| `seeds.tsv` | one setting and database: how far apart the four fits' E-values are |
| `checks.tsv` | chance pairs found over pairs expected, `--ka-seed` 1, with this change |
| `before_after_hp.tsv` | the same for HP, kmerseek 0.6.1 beside this change |

![Slope of each fit beside the slopes of its two halves, and how far apart the halves' E-values are](../../images/evalue_fit_halves_ecoli_yeast.png)

An index that does not warn can still have an uncertain fit. On E. coli with gbmr4 none of the
four seeds warned, while their E-values are up to 1.75 times apart at E = 1 and 5.8 times at
E = 0.001.

`scripts/evalue_check/README.md` says how the jobs run. The kmerseek build is commit 9b4b231,
the "before" build is commit 84cda78 (0.6.1).

```bash
T=scripts/evalue_check/fit_stability_table.py
python $T fits --setting HP=fits_hp_lehninger2 --setting gbmr4=fits_gbmr4 --setting protein20=fits_protein20 > fits.tsv
python scripts/plot_fit_stability.py docs/validation/evalue-fit-stability/fits.tsv -o docs/images/evalue_fit_halves_ecoli_yeast
```
