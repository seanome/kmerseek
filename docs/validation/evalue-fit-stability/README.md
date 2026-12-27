# How much the E-value fit moves with the proteins drawn for it

`kmerseek index` fits K and r_database on 200 proteins drawn from the database. These tables
fit three settings (protein20 k = 5, gbmr4 k = 10, HP k = 15) on E. coli, yeast and a random
copy of E. coli, on four draws of 200 proteins each, and once more on two halves of each draw.
Draw 1 to draw 4 have their own `--ka-seed`, 1 to 4: the `seed` column of the tables is that
number. It is not the matching k-mer that `--ka-fit-from seed` in PR 199 means. One index is made
from each draw.

The fit counts matched regions by their score x, the raw score times lambda, in bins half a unit
of x wide, and puts a line through them. A reading here is chance pairs found over pairs expected
among all pairs at E <= 10, 1 or 0.1. PRs 198 and 199 use the word for the ratio just above and just
below E = 1, so counts above 1.25 cannot be compared between the two.

| File | One row is |
|---|---|
| `fits.tsv` | one index: the fit on all proteins, on each half, and whether it warned |
| `warned.tsv` | one setting and database: how many of the four draws warned |
| `seeds.tsv` | one setting and database: how far apart the four fits' E-values are |
| `fits_nullomer_k.tsv`, `warned_nullomer_k.tsv`, `seeds_nullomer_k.tsv` | the first three tables at the newer k-mer sizes (last section); the third has HP k = 19 and 23 only |
| `one_kmer.tsv` | one setting and database: how many of the score bins each fit reads lie below one matching k-mer, and the fit from that score up |
| `one_kmer_all_alphabets.tsv` | one alphabet: the same count over 720 different fits in the logs of six E-value test runs, which mix builds and settings |
| `checks.tsv` | chance pairs found over pairs expected, `--ka-seed` 1, with this change |
| `windows.tsv` | one setting and database: the scores each draw's fit was read at, and how far apart the four are when all are read at the same scores |
| `split_halves.tsv` | one index: how often it would warn if its halves differed by counting noise alone (1,000 random splits) |
| `bins.tsv` | regions per score bin up to x = 30, from the proteins and from their shuffled copies: what `windows.tsv` and `split_halves.tsv` are made from |
| `before_after_hp.tsv` | the same for HP, kmerseek 0.6.1 beside this change |

![Slope of each fit beside the slopes of its two halves, and how far apart the halves' E-values are](../../images/evalue_fit_halves_ecoli_yeast.png)

An index that does not warn can still have an uncertain fit. On E. coli with gbmr4 none of the
four draws warned, while their E-values are up to 1.75 times apart at E = 1 and 5.8 times at
E = 0.001.

## Why gbmr4 on E. coli gets no warning

![Slope of the gbmr4 fit on E. coli by the scores it is read at, and how far apart four draws are when read at the same scores](../../images/evalue_fit_window_ecoli_gbmr4.png)

**a**, the slope read from eight score bins at a time, by their middle score. **b**, how far
apart the E-values of the four draws are, lower is better.

- **The four fits were read at different scores.** Draws 1, 2 and 4 were read near x = 16 to 20
  and gave slopes of 0.670 to 0.721. Draw 3 was read at 10.5 to 14 and gave 0.796. Read at the
  same scores, 12 to 15.5, all four give 0.789 to 0.799. Their E-values are then 1.06 times
  apart instead of 1.75 at E = 1, and 1.16 instead of 5.83 at E = 0.001.
- **The line bends at the higher scores.** From x = 16 to 19.5 real proteins give 1.27 times the
  regions of their shuffled copies; on the random database it is 1.02 times. The extra regions are
  probably related proteins. The fit should stop where they begin, but it tests one bin at a
  time, and with fewer than 200 regions in each bin above x = 18 this slow rise mostly stays
  within the noise.
- **Both halves bend the same way, so they agree.** In random splits of draws 1, 2 and 4 a half's
  slope is 0.705 to 0.746 on average, also below 0.789 to 0.799. The check sees how far the halves are from
  each other, not how far both are from the right slope.
- **Few regions add noise.** A fit reads up to the last bin with 30 regions, so its top bins are
  always noisy. The random database has no relatives, and its four gbmr4 fits are still 1.45
  times apart at E = 1 (1.08 at x = 12 to 15.5).
- **The check is also weak.** From counting noise alone, the four gbmr4 E. coli indexes would warn
  19% to 47% of the time each, so all four stay silent about 1 time in 5.

Counting noise also explains most of the full slopes that lie outside both halves: 12.7 of the 24
E. coli and yeast indexes are expected to, and 15 do.

Reading every fit at x = 12 to 15.5 is a test, not a proposed fix. It brings the draws closer in
five of the six HP and gbmr4 rows, but on yeast HP gets worse (1.20 to 1.28 at E = 1). The window
was picked by looking at these same counts, and whether its E-values are closer to the chance
pairs found was not tested. protein20 was left out: its bins do not fall on a line.

## Fits read below the score of one k-mer

kmerseek starts its fit above the score with the most regions and does not look at the k-mer size,
in 0.6.1 as in this change. For polarity4 and funcgroups8 that can be below the score of one
matching k-mer, k times lambda. There, real proteins have more regions than their shuffled copies,
and the ratio falls with the score, then levels off near 1. The fit carries the falling trend on,
takes the level part for relatives, and stops there.

![Regions of real proteins over regions of shuffled proteins, by score, polarity4 on E. coli](../../images/evalue_fit_below_one_kmer_ecoli_polarity4.png)

| Setting | Database | r_database now | from one k-mer up | times apart at E = 1, now | from one k-mer up |
|---|---|---|---|---|---|
| protein20, k = 5 | yeast | 0.664 to 0.738 | 0.339 to 0.604 | 1.62 | 8.05 |
| funcgroups8, k = 8 | E. coli | 0.438 to 0.934 | 0.881 to 0.937 | 313 | 1.51 |
| funcgroups8, k = 8 | yeast | 0.874 to 0.916 | 0.775 to 0.874 | 1.29 | 1.84 |
| gbmr4, k = 10 | E. coli | 0.670 to 0.796 | 0.670 to 0.721 | 1.75 | 1.26 |
| polarity4, k = 12 | E. coli | 0.339 to 0.457 | 0.688 to 0.774 | 8.66 | 1.51 |
| polarity4, k = 12 | yeast | 0.172 to 0.224 | 0.797 to 0.875 | 7.34 | 1.36 |

Rows where the start changes little are in `one_kmer.tsv`, which has 24.

- **The warning catches these fits.** In the runs with four draws, 18 fits read at least one bin that
  starts below one k-mer, and all 18 warned.
- **Other alphabets.** Of 720 different fits in the logs of the E-value test runs, 33 read two or
  more such bins: funcgroups8 12 of 39, gbmr7 2 of 3, aro_hyd_arg_chg_pol5 2 of 31, wwmj5 2 of 44,
  polarity4 15 of 30, and none in the other 18 alphabets. The runs mix builds and settings, so
  this shows where it happens, not how often.
- **Dropping those bins but keeping the point where relatives start** leaves 25 of the 33 with
  fewer than the four bins a fit needs, so no fit.
- **Starting both the fit and the comparison with shuffled proteins at one full matching k-mer**
  (`--ka-fit-from seed` in PR 199) gives every
  index a fit. The four draws come closer for polarity4, for funcgroups8 on E. coli and for gbmr4
  on E. coli. They move further apart for funcgroups8 and protein20 on yeast.
- This is a refit from saved counts. This PR does not do it. PR 199 adds it as an
  option and measures found over expected with it.

## At the newer k-mer sizes

E-value tests now use sizes set by which k-mers exist: the smallest k at which at least one
possible k-mer is absent from the human proteome, Swiss-Prot or UniRef50. For HP
(`hp_lehninger2`) that is 19, 23 and 29. gbmr4 uses its UniRef50 size, 10, and protein20 its
UniRef50 size, 6.
Everything above and the other tables use HP k = 15, gbmr4 k = 10 and protein20 k = 5.

The two numbers are how many times apart the four draws' E-values are at E = 1 and at E = 0.001;
1 means they agree.

| Setting | E. coli | yeast | random E. coli |
|---|---|---|---|
| protein20, k = 6 | half-fit failed, with a warning, in 4 of 4 | warned in 4 of 4 | no fit in 4 of 4 |
| gbmr4, k = 10 | warned in 0 of 4; 1.75 and 5.83 | warned in 1 of 4; 1.11 and 1.28 | warned in 0 of 4; 1.45 and 3.92 |
| HP, k = 15 (older size) | warned in 1 of 4; 1.22 and 2.04 | warned in 1 of 4; 1.20 and 1.63 | warned in 0 of 4; 1.26 and 2.12 |
| HP, k = 19 | warned in 0 of 4; 1.47 and 3.20 | warned in 1 of 4; 1.40 and 2.36 | warned in 0 of 4; 1.04 and 1.29 |
| HP, k = 23 | warned in 2 of 4; 1.16 and 1.81 | warned in 2 of 4; 1.48 and 4.23 | warned in 0 of 4; 1.33 and 2.96 |
| HP, k = 29 | no fit in 4 of 4 | no fit in 4 of 4 | no fit in 4 of 4 |

- **HP fits at k = 19 and 23, not at 29.** 200 E. coli proteins give 143,000 to 160,000 matched
  regions at k = 19, 11,800 to 13,500 at 23 and 358 to 417 at 29. The fit needs four score bins
  with 30 regions each. At 29 the index log says there are too few, and nothing is stored.
- **HP at k = 19 on E. coli has the gap gbmr4 has**: no draw warned, and the E-values are 1.47
  times apart at E = 1. Again one draw was read at lower scores than the rest: draw 3 at x = 9.5
  to 13, slope 0.849, the others at 12 to 16, slopes 0.913 to 0.951.
- **The known-answer control passes at k = 19 and 23**: HP on random proteins gives no warning in
  4 of 4 at each. It cannot be run at 29.
- **gbmr4 is unchanged**: its size was already 10.
- **protein20 warns on every index it fits.** Its yeast slopes run from 0.008 to 0.461.
- **0.6.1 and this change agree**: the same 16 fits refused, and the other 32 fit CSVs of HP and
  protein20 identical byte for byte.

`scripts/evalue_check/README.md` says how the jobs run. The kmerseek build is commit 9b4b231,
the "before" build is commit 84cda78 (0.6.1).

```bash
T=scripts/evalue_check/fit_stability_table.py
python $T fits --setting protein20=fits_protein20 --setting gbmr4=fits_gbmr4 --setting HP=fits_hp_lehninger2 > fits.tsv
W=scripts/evalue_check/fit_window.py
python $W table docs/validation/evalue-fit-stability/bins.tsv > windows.tsv
python $W halves docs/validation/evalue-fit-stability/bins.tsv > split_halves.tsv
python $W plot docs/validation/evalue-fit-stability/bins.tsv -o docs/images/evalue_fit_window_ecoli_gbmr4
python scripts/plot_fit_stability.py docs/validation/evalue-fit-stability/fits.tsv -o docs/images/evalue_fit_halves_ecoli_yeast
```
