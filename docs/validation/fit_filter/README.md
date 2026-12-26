# Fit filter check: pairs sharing 1 or 2 k-mers

What `--ka-min-shared-kmers 1` and `2` do to E-values, for hp_lehninger2 k = 15 ("HP"), gbmr4
k = 10 and protein20 k = 5. Each search was run once per setting on Sherlock on 26 Dec 2026 with
`scripts/evalue_check/run_checks.sbatch`. "Before" is kmerseek at commit 84cda78, "after" is
commit 11d1475 with the filter chosen for that alphabet. In the settings files these are the
binaries `kmerseek.before` and `kmerseek.evalue4`.

- `table1.md`: before and after, every query kind, cutoff and query-length group.
- `why.md`: both filters on random and shuffled proteins. E. coli was used to choose, yeast to
  check once afterwards.
- `fits.md`: K and r_database of each fit.
- `summary.txt`: how many rows moved closer to 1, and every row above 1.25 with its value
  before. protein20 keeps filter 1, so its 135 rows cannot change.
- `results.tar.gz`: the per-search tables and fit curves these are made from, with the settings
  each run used (`*.settings.txt`). On yeast, filter 1
  was run only for protein20; for the other two, filter 1 is read from `before`, which it
  matched byte for byte in every search compared.

To remake the tables and the figure in `docs/evalue.md`:

```bash
mkdir -p results && tar xzf docs/validation/fit_filter/results.tar.gz -C results
python scripts/evalue_check/fit_filter_tables.py results --before before \
    --chosen hp_lehninger2=2 gbmr4=2 protein20=1 --out docs/validation/fit_filter
python scripts/evalue_check/plot_fit_filters.py results --out fit_filter_ecoli_random_proteins
```
