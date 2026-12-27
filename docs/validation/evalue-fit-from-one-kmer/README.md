# Starting the E-value fit at the score of one k-mer

`--ka-fit-from one-kmer` against the default, scored as [decision_rule.md](decision_rule.md)
says. All results so far are on E. coli. Yeast has not been checked, and four alphabets are
unfinished: gbmr7, cys2, hp_lehninger_hpc3 and hp_pbotc_1st_ed_hpc3 (gbmr4 also lacks k = 7).
Their searches ran out of memory at 16 GB.

## 36 alphabet and k-mer size pairs, E. coli

![Distance from 1 and readings above 1.25 for each setting, default fit and one-kmer fit](figures/compare_ecoli_all.png)

Each row has six settings: three lambda rules, each without and with the mask. Where the
default fit already starts at or above the score of one k-mer, the option changes nothing.

20 alphabets were run, at 36 pairs. Of their 216 settings, 215 are in the tables: 199 come out the
same, 9 are better and 6 worse by the decision rule, and one has no default fit to compare
with. The missing one is hsdm17 at k = 4 with region-database and the mask. There K cannot be fitted with
either fit (fewer than 4 score bins held 30 regions each). polarity4 at k = 12 is reported
separately below, and is not in the figure.

The settings that change belong to four alphabets:

- polarity4, k = 8: 2 better, 2 worse, 2 the same. The two worse ones have more readings above
  1.25 (14 to 17 and 14 to 16) but a smaller distance from 1 (0.306 to 0.264 and 0.274 to 0.253).
- polarity4, k = 9: with region-length-scaled and region-scaled, no mask, the default finds
  almost no chance pairs, as at k = 12. r_database goes from 0.221 to 0.750 and from 0.267 to
  0.785, and the distance from 1 from 3.57 to 0.36 and from 3.57 to 0.27. Readings above 1.25 go
  from 9 to 10 and from 10 to 14, so the rule calls both worse. Of the other four settings, one
  is better, one is worse and two are the same.
- funcgroups8, k = 8: better in the three settings without the mask (12 to 11, 23 to 22 and 25 to
  20 readings above 1.25), the same in the three with it. In two of the three the distance grows
  a little (0.663 to 0.713, 0.325 to 0.334).
- gbmr4, k = 10: better in three settings, each by one reading above 1.25, and the same in three.
  With region-database the distance also shrinks (0.173 to 0.159 without the mask, 0.180 to 0.168
  with it). With region-scaled and the mask it grows, from 0.153 to 0.211.
- hp_lehninger_c_nonpolar2, k = 22, region-database: without the mask the default fit is refused
  (fewer than 4 usable score bins), and `one-kmer` gives one, with no reading above 1.25. With
  the mask the distance goes from 0.343 to 0.345.

No alphabet here meets the decision rule's test for a new default, better in most of its settings.
polarity4 has 18 settings with k = 12 counted: 3 better, 11 worse and 4 the same.

Most readings above 1.25 stay as they were. They belong mainly to the alphabets with 4 to 20
letters, and there, outside polarity4, gbmr4 and funcgroups8, the option changed no setting.

The option does not repair every bad fit. sdm12 at k = 5 with region-database and no mask is as
far from 1 (3.615) with either fit. Its fit already starts above one k-mer, but only 2.1 raw
scores fall in the fitted range, so the line runs through a staircase (rms 1.11). PR 196's `auto`
uses the closed form when fewer than 4 do.

## polarity4, k = 12, E. coli

![Chance pairs found over expected, polarity4 k = 12 on E. coli, default fit and one-kmer fit](figures/found_over_expected_polarity4_k12_ecoli.png)

Rule region-length-scaled, no mask. With the default, E-values are far too high: 0.8% to 1.8%
of the expected chance pairs are found at E-values above 1 (shuffled and reversed queries).
With `one-kmer`, 74% to 110%. Random sequences on a random database do not change, because
their fit already started above one k-mer.

| Rule | Mask | Readings above 1.25 of 40, default | one-kmer | Distance from 1, default | one-kmer |
|---|---|---|---|---|---|
| region-length-scaled | no | 9 | 10 | 3.446 | 0.278 |
| region-length-scaled | yes | 9 | 10 | 3.521 | 0.235 |
| region-scaled | no | 9 | 10 | 3.535 | 0.242 |
| region-scaled | yes | 9 | 11 | 3.528 | 0.190 |
| region-database | no | 8 | 11 | 3.515 | 0.620 |
| region-database | yes | 7 | 10 | 3.516 | 0.535 |

The decision rule counts readings above 1.25 before it looks at the distance, so by the rule
as written `one-kmer` is worse in all six settings, by one to three readings. A fit that finds almost no
chance pairs cannot exceed 1.25 on those queries, so the rule favours it. The rule was not
changed after this was seen; both columns are reported.

Control: the test build with the default gives the same fits and hits as the build PR 198
used, for region-length-scaled with and without the mask.

Tables: `polarity4_k12_ecoli_before.tsv` (from PR 198), `polarity4_k12_ecoli_after.tsv`,
`compare_ecoli_polarity4_k12.tsv`, `compare_ecoli_quick.tsv` (15 pairs), `compare_ecoli_long.tsv`
(21 pairs). The test build is commit 0de5b264 on
`claude/evalue-from-one-kmer-combined`. Scripts: `scripts/evalue_check/`, run in a folder
that also holds PR 198's scripts of that name.
