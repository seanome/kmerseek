# E-values fitted on pairs sharing 1 or 2 k-mers

20 of the 24 alphabets were indexed with `--ka-min-shared-kmers 1` and with `2` and searched the
same way, with `--min-shared-kmers 2`, on Sherlock on 26 Dec 2026
(`scripts/evalue_check/run_checks.sbatch`). The other four are at the end of the list below.
A search promises E chance pairs per query at E-value E. The tables give pairs found divided by
pairs promised. 1 is right for shuffled and random proteins, below 1 the E-values are too high.
What the numbers mean for the default is in
[docs/evalue.md](../../evalue.md#which-pairs-the-fit-counts---ka-min-shared-kmers).

- [`summary.md`](summary.md): one row per alphabet, k and database.
- [`fits.md`](fits.md): K and r_database of each fit, or "no fit stored".
- `readings.tsv`: every search, cutoff and query length.
- `results.tar.gz`: the counts of each search, the first line of each fit CSV, the index logs and
  the settings of each run.

The binary is kmerseek at commit 11d1475. Later commits change the default, the log messages, and
where a fit is stored, not how it is made or used. With 1, it gives the same fit and hits as
kmerseek before the option existed, which the test `fit_on_one_matches_before` checks.

The k-mer sizes are those from which UniRef50 no longer holds every possible k-mer. The two-letter
alphabets were also run at 19 and 23. For `hp_lehninger2` those are the same point for the human
proteome and Swiss-Prot. For the other five that point is 18 to 20 and 20 to 22.
`hp_lehninger2` at 15 and `protein20` at 5 are shorter than anyone should search with. They are here
to show whether k changes the answer. `protein20` at 5 gives no clear one: of its 27 readings over
all query lengths, 11 are closer to 1 with a fit on 1, 10 with a fit on 2, and 6 are the same.

- `hp_lehninger2` at k = 29 has no fit with the default 200 proteins. The rows given are for
  `--ka-queries 5000 --ka-reference-shuffles 5`.
- `gbmr7` (k = 8), `hp_lehninger_hpc3` and `hp_pbotc_1st_ed_hpc3` (k = 10) are not in the tables. K
  and r_database came out identical with 1 and 2 on E. coli and random E. coli, and on yeast for
  the last two, so every E-value is the same. For `gbmr7` on yeast they differ by about 1 in 10,000.
- `cys2` (k = 12) was not measured: its fit on E. coli did not finish within 90 minutes on 8 cores.

The default was chosen on E. coli. Yeast was run once, afterwards.

To remake the tables and the figure:

```bash
mkdir -p results && tar xzf docs/validation/ka_min_shared_kmers/results.tar.gz -C results
python scripts/evalue_check/min_shared_kmers_tables.py results --out docs/validation/ka_min_shared_kmers
python scripts/evalue_check/plot_min_shared_kmers.py results \
    --out docs/images/ka_min_shared_kmers_found_over_promised_ecoli_yeast
```
