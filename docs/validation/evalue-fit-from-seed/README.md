# Starting the E-value fit at the score of the seed

The seed is one full matching k-mer. `--ka-fit-from seed` fits the line that sets E-values only on
scores of at least the seed. It is not the random number that `--ka-seed` sets. Here the option is
compared with the default, scored as [decision_rule.md](decision_rule.md) says. All results so far
are on E. coli. Yeast has not been checked, and four alphabets are unfinished: gbmr7,
hp_lehninger_hpc3, hp_pbotc_1st_ed_hpc3 and cys2. cys2 will not be run.
Their searches ran out of memory at 16 GB.

The option was called `one-kmer` until 2026-12-27, and the searches here were run with that name.
Their folders and `settings.txt` files on Sherlock keep it: a folder named `one-kmer` holds runs of
what is now `seed`. No index stores the name, and the scripts here read those folders as they are.

A reading here is pairs found over pairs expected, either at E-values from 1 up to a limit of 10 or
more, or from a limit of 0.1 or less up to 1. For polarity4 at k = 12 the upper limit is 10 to 19
and the lower one 0.05 to 0.1 (`to_evalue` and `from_evalue` in its two tables). PRs 190
to 193 and 196 use the same word for the ratio among all pairs at E <= 10, 1 or 0.1, so counts of
readings above 1.25 cannot be compared between those PRs and this one.

The searches used a test build that also has PR 192's `--ka-area score-length` and PR 196's
`--ka-constants`, so they are not results of this branch alone.

## 38 alphabet and k-mer size pairs, E. coli

![Distance from 1 and readings above 1.25 for each setting, default fit and fit from the seed](figures/compare_ecoli_all.png)

Alphabets are in the order of `scripts/evalue_check/alphabet_order.py`. Each row has six settings: three lambda rules, each without and with the mask. gbmr4 at k = 7 has two, because its searches are long and only region-length-scaled was run.

20 alphabets were run, at 38 pairs. Of their 224 settings, 223 are in the tables: 201 come out the
same, 9 are better and 12 worse by the decision rule, and one has no default fit to compare
with. Of the 12 worse, 8 are polarity4 settings whose default fit finds almost no chance pairs
(k = 9 and 12, below). The missing one is hsdm17 at k = 4 with region-database and the mask. There K cannot be fitted with
either fit (fewer than 4 score bins held 30 regions each). polarity4 at k = 12
is also described separately below.

The option acts in two ways, and only the first is what it was made for. 22 of the 223
settings get another fit (`fits_ecoli.tsv`):

- In 8, all polarity4 at k = 9 and 12, the default fit starts below the score of one k-mer.
  r_database goes from between 0.17 and 0.37 to between 0.71 and 0.79. The distance from 1 falls from about 3.5 to
  between 0.19 and 0.62 in all 8, and readings above 1.25 rise by 1 to 4.
- In 13, the default fit was already read above that score, and the option still moves it. Related sequences are
  taken to begin where real over shuffled counts leave a line through the eight lowest bins in
  use. Leaving out low bins shifts that line. By the decision rule 9 of these are better and 4
  worse, and no distance changes by more than 0.08.
- In 1, the default gives no fit (hp_lehninger_c_nonpolar2, below).

The settings that change belong to four alphabets:

- funcgroups8, k = 8: better in the three settings without the mask (12 to 11, 23 to 22 and 25 to
  20 readings above 1.25), the same in the three with it. In two of the three the distance grows
  a little (0.663 to 0.713, 0.325 to 0.334).
- gbmr4, k = 10: better in three settings, each by one reading above 1.25, and the same in three.
  With region-database the distance also shrinks (0.173 to 0.159 without the mask, 0.180 to 0.168
  with it). In those two only the fit on the random database moved, from x 16.5 to 20.5 down to
  12.5 to 16.5. The E. coli fit is the same on both sides (r_database 0.733 and 0.725, both at
  x 16.0 to 20.0), so only the readings of random sequences on a random database changed. The
  other 7 of the 9 better settings have a new E. coli fit. With region-scaled and the mask the
  distance grows, from 0.153 to 0.211.
- gbmr4, k = 7, region-length-scaled: the fit is the same with either value, because the default
  already starts at x = 15, far above the score of one k-mer (between 5 and 5.5). Chance queries on E. coli read
  0.85 to 1.06. Random sequences on a random database read 1.46 to 1.57, so 10 of 40 readings are
  above 1.25 with and without the mask.
- polarity4, k = 8: 2 better, 2 worse, 2 the same. The two worse ones have more readings above
  1.25 (14 to 17 and 14 to 16) but a smaller distance from 1 (0.306 to 0.264 and 0.274 to 0.253).
- polarity4, k = 9: with region-length-scaled and region-scaled, no mask, the default finds
  almost no chance pairs, as at k = 12. r_database goes from 0.221 to 0.750 and from 0.267 to
  0.785, and the distance from 1 from 3.57 to 0.36 and from 3.57 to 0.27. Readings above 1.25 go
  from 9 to 10 and from 10 to 14, so the rule calls both worse. Of the other four settings, one
  is better, one is worse and two are the same.
- hp_lehninger_c_nonpolar2, k = 22, region-database: without the mask the default fit is refused
  because the line rises with the score, and `seed` gives one, with no reading above 1.25.
  The default reads x = 6.5 to 10, where the counts still go up and down. kmerseek's message
  names too few score bins, which is not the reason here. With
  the mask the distance goes from 0.343 to 0.345.

No alphabet here meets the decision rule's test for a new default, better in most of its settings.
polarity4 has 18 settings: 3 better, 11 worse and 4 the same.

Most readings above 1.25 stay as they were. They belong mainly to the alphabets with 4 to 20
letters, and there, outside polarity4, gbmr4 and funcgroups8, the option changed no setting.

The option does not repair every bad fit. sdm12 at k = 5 with region-database and no mask is as
far from 1 (3.615) with either fit. Its fit already starts above one k-mer, but only 2.1 raw
scores fall in the fitted range, so the line runs through a staircase (rms 1.11). PR 196's `auto`
uses the closed form when fewer than 4 do.

## Added afterwards: 95% of readings at most 1.25

Olga set this limit on 2026-12-27, after the results above were read. It does not replace the
decision rule or its verdict. A setting passes with at most 2 of its 40 readings above 1.25, and
among passing settings the smallest distance from 1 comes first.

With the default 74 of 223 settings pass, and with `seed` 75. The extra one is
hp_lehninger_c_nonpolar2, k = 22, region-database without the mask, which has no default fit. No
setting that passed stops passing, and the first setting of every pair is the same with either fit.

71 of the 74 are two-letter alphabets, where all 72 settings pass with `seed`. The other 3 are
protein20 at k = 5 (2 settings) and uniprot18 at k = 4 (1), and their distances from 1 are large
(1.215 and 2.533 for the first settings): they pass because few chance pairs are found, not because
E-values are right. No setting of polarity4, gbmr4 or funcgroups8 passes with either fit; the fewest
readings above 1.25 there are 7 of 40 (default) and 9 (`seed`). `pass_95_percent_ecoli.tsv` has a
row for each pair and fit, made by `scripts/evalue_check/pass_95_percent.py`.

## polarity4, k = 12, E. coli

![Chance pairs found over expected, polarity4 k = 12 on E. coli, default fit and fit from the seed](figures/found_over_expected_polarity4_k12_ecoli.png)

Rule region-length-scaled, no mask. With the default, E-values are far too high.
Shuffled and reversed queries read 0.009 to 0.018 at E-values above 1 and 0.000 to 0.003 below 1.
With `seed` they read 0.74 to 1.10 above 1. Below 1, shuffled and reversed yeast still read 0.54
and 0.62, and shuffled E. coli 1.02. Random sequences on a random database read 1.26 above 1 and
1.38 below 1, both over the limit. The option does not change them: `seed` gives the same fit there.

| Rule | Mask | Readings above 1.25 of 40, default | from the seed | Distance from 1, default | from the seed |
|---|---|---|---|---|---|
| region-length-scaled | no | 9 | 10 | 3.446 | 0.278 |
| region-length-scaled | yes | 9 | 10 | 3.521 | 0.235 |
| region-scaled | no | 9 | 10 | 3.535 | 0.242 |
| region-scaled | yes | 9 | 11 | 3.528 | 0.190 |
| region-database | no | 8 | 11 | 3.515 | 0.620 |
| region-database | yes | 7 | 10 | 3.516 | 0.535 |

The distance counts a reading below 0.01 as 0.01. With the default, 4 to 6 of the 8 readings
behind each distance are that low, so most of each default distance comes from this floor.

The decision rule counts readings above 1.25 before it looks at the distance, so by the rule
as written `seed` is worse in all six settings, by one to three readings. A fit that finds almost no
chance pairs cannot exceed 1.25 on those queries, so the rule favours it. The rule was not
changed after this was seen; both columns are reported.

Control: the test build with the default gives the same fits and hits as the build PR 198
used, for region-length-scaled with and without the mask.

Tables: `polarity4_k12_ecoli_before.tsv` (from PR 198), `polarity4_k12_ecoli_after.tsv`,
`compare_ecoli_polarity4_k12.tsv`, `compare_ecoli_quick.tsv` (15 pairs), `compare_ecoli_long.tsv`
(21 pairs), `compare_ecoli_gbmr4_k7.tsv`, and `fits_ecoli.tsv`, the r_database and fitted scores of every search on both sides. The test build is commit 0de5b264 on
`claude/evalue-from-one-kmer-combined`. Scripts: `scripts/evalue_check/`, run in a folder
that also holds PR 198's scripts of that name.

## The test case, 25 proteins

![Regions per score bin for 25 BCL-2-like proteins and their shuffled copies, polarity4 k = 9, with the scores both fits read](figures/fit_from_seed_test_polarity4_k9_25_proteins.png)

`test_fit_from_seed_reads_no_bin_below_it` uses these counts
(`polarity4_k9_25_proteins_counts.tsv`). The default reads the bins from x = 8.5, and `seed`
those from x = 9. Ten real regions between x = 22 and 79 are not drawn.
