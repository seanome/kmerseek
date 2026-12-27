# Legends of Figures S1 to S7: are kmerseek's E-values right?

`scripts/legends.py` writes this file, and `make` runs it. Its numbers are read from the values the figures draw.

## Figure S1. Found over expected for every alphabet under every calibration tried.

**What the marks are**

- An **E-value** is the number of chance matches expected with a score this good.
- **Found over expected** is the number of query-target pairs whose lowest region E-value is at or below a cutoff, divided by cutoff × number of queries. 1 means the E-values are right. Below 1 they are too high (kmerseek understates its hits). Above 1 they are too low.
- **HP** is the kmerseek setting with the alphabet `hp_lehninger2` (two classes, hydrophobic and polar) and k-mers of 15 residues. `gbmr4` has four classes and k = 10. `protein20` is the 20 amino acids and k = 5.
- ***K*** and ***r*<sub>database</sub>** are the two constants that turn a raw score into an E-value. The **default fit** reads them from a line fitted to the chance regions of 200 database proteins.
- A **rule** says from where the chance of two positions matching is counted. **The rule `pair`** counts it from the two whole proteins. **The rule `region-scaled`** counts it from each region's own matching positions, scaled by how alike the two proteins' class shares are. **The default rule** (`region-length-scaled`) does the same, and scales less as the region grows.
- The **closed form** computes *K* from the database's class shares and sets *r*<sub>database</sub> to 1. No line is fitted.
- A **calibration draw** is the random choice of 200 database proteins for the fit; a seed (1 to 4) names it.
- **Shuffled** proteins keep each protein's length and how often each pair of neighbouring residues occurs. They have no true relatives, so every pair found is a chance match.
- Measured: default rule, default fit.
- Measured: the rule `pair`, default fit.
- Measured: the rule `region-scaled`, default fit.
- Measured: default rule, fit on shuffled sequences.
- Measured: default rule, closed form.
- Measured: the rule `pair`, closed form.
- Measured: the rule `region-scaled`, closed form.
- Measured: default rule and fit, one shared k-mer.
- Measured: automatic closed form †.
- Measured: search area by score length †.
- Measured: fit with the search's k-mer filter †.
- Computed: default search scored with another calibration draw (seed 2, 3 or 4).
- Computed: what right E-values would read.
- Computed: approximate 95% range.
- Found over expected 0.8 to 1.25.
- Found over expected = 1.
- The limit 1.25.
- † measured by this pull request.
- Not measured: no search, or no default calibration.
- Measured: automatic closed form.
- Measured: search area by score length.
- Measured: fit with the search's k-mer filter.
- This value is above 1.25.
- The upper mark of each strip is E ≤ 10 and the lower mark is E ≤ 1.
- S1c, calibration 8: of the 15 alphabets with a default fit, only `dayhoff6`, `aro_hyd_chg_pol4`, `aro_hyd_arg_chg_pol5`, `wwmj5` and `funcgroups8` get the closed form. The other 10 keep the fitted line, and their numbers are the default's.
- `protein20` with the closed form: right E-values would read 0.34, not 1, because its raw scores are whole numbers and one score point changes the E-value 16-fold.
- Calibrations 1 to 7 use the shuffled queries of 25 December. Calibrations 8 to 10 use a new shuffle, so compare them with the new default, not with calibration 1.
- A number in brackets after a ratio is the count of pairs found, given when it is 10 or fewer.

**What to see**

HP with the default calibration finds 0.69 of the pairs its E-values promise at E ≤ 10 and 0.66 at E ≤ 1. The rule `pair` brings HP to 0.98, but Figure S4 shows why it cannot be used. The three new calibrations hardly move HP at E ≤ 10: they read 0.67, 0.66, 0.68, and the default on the same new shuffled queries reads 0.67. Calibration 8 keeps the fitted line for HP, so it is the default again and not a test of the closed form on HP. Of the 14 other alphabets that could be measured, 12 are below 0.8 at E ≤ 10; the lowest are `polarity4` (0.00), `gbmr7` (0.00), `funcgroups8` (0.11). S1c: at E ≤ 10, the fit on shuffled sequences puts 10 of 15 alphabets between 0.8 and 1.25, and the default puts 2. The queries here are shuffled proteins too, so this comparison favours that fit. With it, `hp_lehninger_hpc3` and `hp_pbotc_1st_ed_hpc3` go above 1.25 at E ≤ 1: 1.47 and 1.69.

**Measured or computed, and from which table**

- Marks without †: measured, `found_over_expected_all_runs.csv`, column `found_over_expected`, 25 December 2026, kmerseek 0.6.1, commit `3eb942c`.
- Calibration 7: computed by scoring the measured rows again with the fits of seeds 2, 3 and 4, `experiment-critic/found_over_expected_under_other_draws.csv`.
- Open circles: computed, `comparisons/overview_by_setting_query_kind_rule_fit.csv`, column `model_step_factor`. Calibration 8 has the same *K* (0.93) and *r*<sub>database</sub> (1) for `protein20`, so the same circle is drawn there.
- 95% ranges: computed, (found ± 1.96 × √found) / expected.
- Marks with †: measured, `part_b_found_over_expected.csv`, same columns.
- S1c: measured, `part_b_by_calibration.csv`, column `found_over_expected`; the columns `rule`, `fit`, `min_shared_kmers` and `kmerseek_commit` say what was run.
- † Part B, measured by this pull request: 2026-12-26, kmerseek 0.6.1, commit `3eb942c`. Queries: every 8th protein. `shuffle_fasta_2mer.py` made the shuffled ones (seed 1).
- † Calibration 8 (automatic closed form), measured by this pull request: 2026-12-26, branch `claude/evalue-closed-form-k-562bfc`, commit `4cfd49b`, index flag `--ka-constants`. It uses the closed form only where the range of the fitted line holds fewer than 4 raw scores, and keeps the fitted line elsewhere. HP and `gbmr4` keep the fitted line and `protein20` gets the closed form (`tables/part_b_logs/`, the files ending in `auto.log`).
- † Calibration 9 (search area by score length), measured by this pull request: 2026-12-26, branch `claude/evalue-search-area-7b091c`, commit `9bb0c9c`, index flag `--ka-area`.
- † Calibration 10 (fit with the search's k-mer filter), measured by this pull request: 2026-12-26, branch `claude/evalue-fit-kmer-filter-a58e5f`, commit `58d7f32`, index flag `--ka-min-shared-kmers`.

<details><summary>Counts behind the numbers of S1a</summary>

| Place in the figure | Mark | Ratio | Pairs found | Pairs expected | Queries |
|---|---|--:|--:|--:|--:|
| HP, 1. default, E ≤ 10 | default rule, default fit | 0.69 | 5,236 | 7,590 | 759 |
| HP, 1. default, E ≤ 1 | default rule, default fit | 0.66 | 498 | 759 | 759 |
| gbmr4, 1. default, E ≤ 10 | default rule, default fit | 0.72 | 2,722 | 3,800 | 380 |
| gbmr4, 1. default, E ≤ 1 | default rule, default fit | 0.54 | 207 | 380 | 380 |
| protein20, 1. default, E ≤ 10 | default rule, default fit | 0.81 | 49,025 | 60,670 | 6,067 |
| protein20, 1. default, E ≤ 1 | default rule, default fit | 0.15 | 903 | 6,067 | 6,067 |
| HP, 2. fit on shuffled sequences, E ≤ 10 | default rule, fit on shuffled sequences | 0.80 | 6,094 | 7,590 | 759 |
| HP, 2. fit on shuffled sequences, E ≤ 1 | default rule, fit on shuffled sequences | 0.76 | 579 | 759 | 759 |
| protein20, 3. closed form, E ≤ 10 | default rule, closed form | 0.23 | 13,835 | 60,670 | 6,067 |
| protein20, 3. closed form, E ≤ 1 | default rule, closed form | 0.25 | 1,512 | 6,067 | 6,067 |
| HP, 4. the rule `pair`, E ≤ 10 | the rule `pair`, default fit | 0.98 | 7,437 | 7,590 | 759 |
| HP, 4. the rule `pair`, E ≤ 1 | the rule `pair`, default fit | 0.96 | 732 | 759 | 759 |
| gbmr4, 4. the rule `pair`, E ≤ 10 | the rule `pair`, default fit | 0.86 | 1,632 | 1,900 | 190 |
| gbmr4, 4. the rule `pair`, E ≤ 1 | the rule `pair`, default fit | 0.94 | 179 | 190 | 190 |
| protein20, 4. the rule `pair`, E ≤ 10 | the rule `pair`, default fit | 0.75 | 45,295 | 60,670 | 6,067 |
| protein20, 4. the rule `pair`, E ≤ 10 | the rule `pair`, closed form | 0.27 | 16,494 | 60,670 | 6,067 |
| protein20, 4. the rule `pair`, E ≤ 1 | the rule `pair`, default fit | 0.27 | 1,610 | 6,067 | 6,067 |
| protein20, 4. the rule `pair`, E ≤ 1 | the rule `pair`, closed form | 0.34 | 2,050 | 6,067 | 6,067 |
| HP, 5. the rule `region-scaled`, E ≤ 10 | the rule `region-scaled`, default fit | 0.84 | 6,374 | 7,590 | 759 |
| HP, 5. the rule `region-scaled`, E ≤ 1 | the rule `region-scaled`, default fit | 0.86 | 651 | 759 | 759 |
| gbmr4, 5. the rule `region-scaled`, E ≤ 10 | the rule `region-scaled`, default fit | 0.79 | 1,508 | 1,900 | 190 |
| gbmr4, 5. the rule `region-scaled`, E ≤ 1 | the rule `region-scaled`, default fit | 0.68 | 129 | 190 | 190 |
| protein20, 5. the rule `region-scaled`, E ≤ 10 | the rule `region-scaled`, closed form | 0.25 | 15,167 | 60,670 | 6,067 |
| protein20, 5. the rule `region-scaled`, E ≤ 1 | the rule `region-scaled`, closed form | 0.29 | 1,756 | 6,067 | 6,067 |
| HP, 6. one shared k-mer, E ≤ 10 | default rule and fit, one shared k-mer | 0.72 | 5,438 | 7,590 | 759 |
| HP, 6. one shared k-mer, E ≤ 1 | default rule and fit, one shared k-mer | 0.68 | 513 | 759 | 759 |
| gbmr4, 6. one shared k-mer, E ≤ 10 | default rule and fit, one shared k-mer | 0.72 | 2,730 | 3,800 | 380 |
| gbmr4, 6. one shared k-mer, E ≤ 1 | default rule and fit, one shared k-mer | 0.55 | 208 | 380 | 380 |
| protein20, 6. one shared k-mer, E ≤ 10 | default rule and fit, one shared k-mer | 1.08 | 65,822 | 60,670 | 6,067 |
| protein20, 6. one shared k-mer, E ≤ 1 | default rule and fit, one shared k-mer | 0.15 | 908 | 6,067 | 6,067 |
| protein20, 7. calibration draws, E ≤ 1 | default search scored with another calibration draw (seed 2, 3 or 4) | 0.01 | 68 | 6,067 | 6,067 |
| HP, 8. automatic closed form, E ≤ 10 | automatic closed form | 0.67 | 5,057 | 7,590 | 759 |
| HP, 8. automatic closed form, E ≤ 1 | automatic closed form | 0.58 | 439 | 759 | 759 |
| gbmr4, 8. automatic closed form, E ≤ 10 | automatic closed form | 0.69 | 5,252 | 7,590 | 759 |
| gbmr4, 8. automatic closed form, E ≤ 1 | automatic closed form | 0.50 | 383 | 759 | 759 |
| protein20, 8. automatic closed form, E ≤ 10 | automatic closed form | 0.23 | 1,718 | 7,590 | 759 |
| protein20, 8. automatic closed form, E ≤ 1 | automatic closed form | 0.26 | 197 | 759 | 759 |
| HP, 9. search area by score length, E ≤ 10 | search area by score length | 0.66 | 5,044 | 7,590 | 759 |
| HP, 9. search area by score length, E ≤ 1 | search area by score length | 0.68 | 513 | 759 | 759 |
| gbmr4, 9. search area by score length, E ≤ 10 | search area by score length | 0.68 | 5,195 | 7,590 | 759 |
| gbmr4, 9. search area by score length, E ≤ 1 | search area by score length | 0.50 | 381 | 759 | 759 |
| protein20, 9. search area by score length, E ≤ 10 | search area by score length | 0.75 | 5,714 | 7,590 | 759 |
| protein20, 9. search area by score length, E ≤ 1 | search area by score length | 0.15 | 113 | 759 | 759 |
| HP, 10. fit with the search's k-mer filter, E ≤ 10 | fit with the search's k-mer filter | 0.68 | 5,172 | 7,590 | 759 |
| HP, 10. fit with the search's k-mer filter, E ≤ 1 | fit with the search's k-mer filter | 0.58 | 440 | 759 | 759 |
| gbmr4, 10. fit with the search's k-mer filter, E ≤ 10 | fit with the search's k-mer filter | 0.69 | 5,274 | 7,590 | 759 |
| gbmr4, 10. fit with the search's k-mer filter, E ≤ 1 | fit with the search's k-mer filter | 0.50 | 383 | 759 | 759 |
| protein20, 10. fit with the search's k-mer filter, E ≤ 10 | fit with the search's k-mer filter | 0.77 | 5,863 | 7,590 | 759 |
| protein20, 10. fit with the search's k-mer filter, E ≤ 1 | fit with the search's k-mer filter | 0.14 | 108 | 759 | 759 |

</details>

<details><summary>Counts behind the numbers of S1b</summary>

| Place in the figure | Mark | Ratio | Pairs found | Pairs expected | Queries |
|---|---|--:|--:|--:|--:|
| dayhoff6, E ≤ 10 | default rule, default fit | 0.67 | 5,101 | 7,590 | 759 |
| dayhoff6, E ≤ 1 | default rule, default fit | 0.55 | 418 | 759 | 759 |
| hp_thomas_dill2, E ≤ 10 | default rule, default fit | 0.71 | 5,393 | 7,590 | 759 |
| hp_thomas_dill2, E ≤ 1 | default rule, default fit | 0.63 | 475 | 759 | 759 |
| hp_kyte_doolittle2, E ≤ 10 | default rule, default fit | 0.86 | 6,509 | 7,590 | 759 |
| hp_kyte_doolittle2, E ≤ 1 | default rule, default fit | 0.76 | 579 | 759 | 759 |
| hp_thomas_dill_no_c2, E ≤ 10 | default rule, default fit | 0.73 | 5,546 | 7,590 | 759 |
| hp_thomas_dill_no_c2, E ≤ 1 | default rule, default fit | 0.67 | 506 | 759 | 759 |
| hp_lehninger_c_nonpolar2, E ≤ 10 | default rule, default fit | 0.57 | 4,330 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, E ≤ 1 | default rule, default fit | 0.45 | 341 | 759 | 759 |
| hp_lehninger_hpc3, E ≤ 10 | default rule, default fit | 0.62 | 4,720 | 7,590 | 759 |
| hp_lehninger_hpc3, E ≤ 1 | default rule, default fit | 0.51 | 389 | 759 | 759 |
| hp_pbotc_1st_ed2, E ≤ 10 | default rule, default fit | 0.86 | 6,520 | 7,590 | 759 |
| hp_pbotc_1st_ed2, E ≤ 1 | default rule, default fit | 0.96 | 726 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, E ≤ 10 | default rule, default fit | 0.77 | 5,843 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, E ≤ 1 | default rule, default fit | 0.61 | 463 | 759 | 759 |
| polarity4, E ≤ 10 | default rule, default fit | 0.00 | 0 | 7,590 | 759 |
| polarity4, E ≤ 1 | default rule, default fit | 0.00 | 0 | 759 | 759 |
| aro_hyd_chg_pol4, E ≤ 10 | default rule, default fit | 0.70 | 5,337 | 7,590 | 759 |
| aro_hyd_chg_pol4, E ≤ 1 | default rule, default fit | 0.56 | 424 | 759 | 759 |
| aro_hyd_arg_chg_pol5, E ≤ 10 | default rule, default fit | 0.73 | 5,525 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, E ≤ 1 | default rule, default fit | 0.58 | 440 | 759 | 759 |
| wwmj5, E ≤ 10 | default rule, default fit | 0.67 | 5,049 | 7,590 | 759 |
| wwmj5, E ≤ 1 | default rule, default fit | 0.60 | 458 | 759 | 759 |
| gbmr7, E ≤ 10 | default rule, default fit | 0.00 | 0 | 7,590 | 759 |
| gbmr7, E ≤ 1 | default rule, default fit | 0.00 | 0 | 759 | 759 |
| funcgroups8, E ≤ 10 | default rule, default fit | 0.11 | 821 | 7,590 | 759 |
| funcgroups8, E ≤ 1 | default rule, default fit | 0.02 | 18 | 759 | 759 |

</details>

<details><summary>Counts behind the numbers of S1c</summary>

| Place in the figure | Mark | Ratio | Pairs found | Pairs expected | Queries |
|---|---|--:|--:|--:|--:|
| hp_lehninger2, default, E ≤ 10 | default rule, default fit | 0.67 | 5,057 | 7,590 | 759 |
| hp_lehninger2, default, E ≤ 1 | default rule, default fit | 0.58 | 439 | 759 | 759 |
| hp_lehninger2, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.79 | 6,001 | 7,590 | 759 |
| hp_lehninger2, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.70 | 530 | 759 | 759 |
| hp_lehninger2, pair, E ≤ 10 | the rule `pair`, default fit | 0.97 | 7,385 | 7,590 | 759 |
| hp_lehninger2, pair, E ≤ 1 | the rule `pair`, default fit | 0.94 | 710 | 759 | 759 |
| hp_lehninger2, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.84 | 6,374 | 7,590 | 759 |
| hp_lehninger2, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.77 | 584 | 759 | 759 |
| hp_lehninger2, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.69 | 5,268 | 7,590 | 759 |
| hp_lehninger2, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.60 | 452 | 759 | 759 |
| hp_lehninger2, auto, E ≤ 10 | automatic closed form | 0.67 | 5,057 | 7,590 | 759 |
| hp_lehninger2, auto, E ≤ 1 | automatic closed form | 0.58 | 439 | 759 | 759 |
| hp_lehninger2, area, E ≤ 10 | search area by score length | 0.66 | 5,044 | 7,590 | 759 |
| hp_lehninger2, area, E ≤ 1 | search area by score length | 0.68 | 513 | 759 | 759 |
| hp_lehninger2, filter, E ≤ 10 | fit with the search's k-mer filter | 0.68 | 5,172 | 7,590 | 759 |
| hp_lehninger2, filter, E ≤ 1 | fit with the search's k-mer filter | 0.58 | 440 | 759 | 759 |
| dayhoff6, default, E ≤ 10 | default rule, default fit | 0.67 | 5,101 | 7,590 | 759 |
| dayhoff6, default, E ≤ 1 | default rule, default fit | 0.55 | 418 | 759 | 759 |
| dayhoff6, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.84 | 6,371 | 7,590 | 759 |
| dayhoff6, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.90 | 683 | 759 | 759 |
| dayhoff6, pair, E ≤ 10 | the rule `pair`, default fit | 0.64 | 4,893 | 7,590 | 759 |
| dayhoff6, pair, E ≤ 1 | the rule `pair`, default fit | 0.43 | 329 | 759 | 759 |
| dayhoff6, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.70 | 5,310 | 7,590 | 759 |
| dayhoff6, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.60 | 458 | 759 | 759 |
| dayhoff6, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.77 | 5,808 | 7,590 | 759 |
| dayhoff6, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.60 | 454 | 759 | 759 |
| dayhoff6, auto, E ≤ 10 | automatic closed form | 0.25 | 1,877 | 7,590 | 759 |
| dayhoff6, auto, E ≤ 1 | automatic closed form | 0.25 | 193 | 759 | 759 |
| dayhoff6, area, E ≤ 10 | search area by score length | 0.66 | 5,043 | 7,590 | 759 |
| dayhoff6, area, E ≤ 1 | search area by score length | 0.55 | 418 | 759 | 759 |
| dayhoff6, filter, E ≤ 10 | fit with the search's k-mer filter | 0.70 | 5,295 | 7,590 | 759 |
| dayhoff6, filter, E ≤ 1 | fit with the search's k-mer filter | 0.39 | 293 | 759 | 759 |
| hp_thomas_dill2, default, E ≤ 10 | default rule, default fit | 0.71 | 5,393 | 7,590 | 759 |
| hp_thomas_dill2, default, E ≤ 1 | default rule, default fit | 0.63 | 475 | 759 | 759 |
| hp_thomas_dill2, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.88 | 6,667 | 7,590 | 759 |
| hp_thomas_dill2, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.83 | 630 | 759 | 759 |
| hp_thomas_dill2, pair, E ≤ 10 | the rule `pair`, default fit | 0.68 | 5,191 | 7,590 | 759 |
| hp_thomas_dill2, pair, E ≤ 1 | the rule `pair`, default fit | 0.59 | 450 | 759 | 759 |
| hp_thomas_dill2, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.83 | 6,335 | 7,590 | 759 |
| hp_thomas_dill2, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.73 | 557 | 759 | 759 |
| hp_thomas_dill2, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.73 | 5,512 | 7,590 | 759 |
| hp_thomas_dill2, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.64 | 482 | 759 | 759 |
| hp_thomas_dill2, auto, E ≤ 10 | automatic closed form | 0.71 | 5,393 | 7,590 | 759 |
| hp_thomas_dill2, auto, E ≤ 1 | automatic closed form | 0.63 | 475 | 759 | 759 |
| hp_thomas_dill2, area, E ≤ 10 | search area by score length | 0.70 | 5,316 | 7,590 | 759 |
| hp_thomas_dill2, area, E ≤ 1 | search area by score length | 0.66 | 504 | 759 | 759 |
| hp_thomas_dill2, filter, E ≤ 10 | fit with the search's k-mer filter | 0.73 | 5,526 | 7,590 | 759 |
| hp_thomas_dill2, filter, E ≤ 1 | fit with the search's k-mer filter | 0.64 | 485 | 759 | 759 |
| hp_kyte_doolittle2, default, E ≤ 10 | default rule, default fit | 0.86 | 6,509 | 7,590 | 759 |
| hp_kyte_doolittle2, default, E ≤ 1 | default rule, default fit | 0.76 | 579 | 759 | 759 |
| hp_kyte_doolittle2, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.95 | 7,210 | 7,590 | 759 |
| hp_kyte_doolittle2, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.81 | 613 | 759 | 759 |
| hp_kyte_doolittle2, pair, E ≤ 10 | the rule `pair`, default fit | 0.67 | 5,106 | 7,590 | 759 |
| hp_kyte_doolittle2, pair, E ≤ 1 | the rule `pair`, default fit | 0.54 | 410 | 759 | 759 |
| hp_kyte_doolittle2, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.98 | 7,441 | 7,590 | 759 |
| hp_kyte_doolittle2, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.85 | 642 | 759 | 759 |
| hp_kyte_doolittle2, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.87 | 6,622 | 7,590 | 759 |
| hp_kyte_doolittle2, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.77 | 583 | 759 | 759 |
| hp_kyte_doolittle2, auto, E ≤ 10 | automatic closed form | 0.86 | 6,509 | 7,590 | 759 |
| hp_kyte_doolittle2, auto, E ≤ 1 | automatic closed form | 0.76 | 579 | 759 | 759 |
| hp_kyte_doolittle2, area, E ≤ 10 | search area by score length | 0.85 | 6,438 | 7,590 | 759 |
| hp_kyte_doolittle2, area, E ≤ 1 | search area by score length | 0.85 | 646 | 759 | 759 |
| hp_kyte_doolittle2, filter, E ≤ 10 | fit with the search's k-mer filter | 0.87 | 6,626 | 7,590 | 759 |
| hp_kyte_doolittle2, filter, E ≤ 1 | fit with the search's k-mer filter | 0.77 | 584 | 759 | 759 |
| hp_thomas_dill_no_c2, default, E ≤ 10 | default rule, default fit | 0.73 | 5,546 | 7,590 | 759 |
| hp_thomas_dill_no_c2, default, E ≤ 1 | default rule, default fit | 0.67 | 506 | 759 | 759 |
| hp_thomas_dill_no_c2, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.91 | 6,874 | 7,590 | 759 |
| hp_thomas_dill_no_c2, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.95 | 718 | 759 | 759 |
| hp_thomas_dill_no_c2, pair, E ≤ 10 | the rule `pair`, default fit | 0.66 | 5,014 | 7,590 | 759 |
| hp_thomas_dill_no_c2, pair, E ≤ 1 | the rule `pair`, default fit | 0.56 | 427 | 759 | 759 |
| hp_thomas_dill_no_c2, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.71 | 5,387 | 7,590 | 759 |
| hp_thomas_dill_no_c2, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.59 | 448 | 759 | 759 |
| hp_thomas_dill_no_c2, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.75 | 5,674 | 7,590 | 759 |
| hp_thomas_dill_no_c2, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.68 | 513 | 759 | 759 |
| hp_thomas_dill_no_c2, auto, E ≤ 10 | automatic closed form | 0.73 | 5,546 | 7,590 | 759 |
| hp_thomas_dill_no_c2, auto, E ≤ 1 | automatic closed form | 0.67 | 506 | 759 | 759 |
| hp_thomas_dill_no_c2, area, E ≤ 10 | search area by score length | 0.73 | 5,533 | 7,590 | 759 |
| hp_thomas_dill_no_c2, area, E ≤ 1 | search area by score length | 0.71 | 540 | 759 | 759 |
| hp_thomas_dill_no_c2, filter, E ≤ 10 | fit with the search's k-mer filter | 0.77 | 5,819 | 7,590 | 759 |
| hp_thomas_dill_no_c2, filter, E ≤ 1 | fit with the search's k-mer filter | 0.75 | 567 | 759 | 759 |
| hp_lehninger_c_nonpolar2, default, E ≤ 10 | default rule, default fit | 0.57 | 4,330 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, default, E ≤ 1 | default rule, default fit | 0.45 | 341 | 759 | 759 |
| hp_lehninger_c_nonpolar2, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.80 | 6,068 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.74 | 564 | 759 | 759 |
| hp_lehninger_c_nonpolar2, pair, E ≤ 10 | the rule `pair`, default fit | 0.88 | 6,714 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, pair, E ≤ 1 | the rule `pair`, default fit | 0.79 | 597 | 759 | 759 |
| hp_lehninger_c_nonpolar2, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.77 | 5,845 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.67 | 509 | 759 | 759 |
| hp_lehninger_c_nonpolar2, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.59 | 4,490 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.46 | 350 | 759 | 759 |
| hp_lehninger_c_nonpolar2, auto, E ≤ 10 | automatic closed form | 0.57 | 4,330 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, auto, E ≤ 1 | automatic closed form | 0.45 | 341 | 759 | 759 |
| hp_lehninger_c_nonpolar2, area, E ≤ 10 | search area by score length | 0.59 | 4,459 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, area, E ≤ 1 | search area by score length | 0.62 | 468 | 759 | 759 |
| hp_lehninger_c_nonpolar2, filter, E ≤ 10 | fit with the search's k-mer filter | 0.58 | 4,422 | 7,590 | 759 |
| hp_lehninger_c_nonpolar2, filter, E ≤ 1 | fit with the search's k-mer filter | 0.45 | 345 | 759 | 759 |
| hp_lehninger_hpc3, default, E ≤ 10 | default rule, default fit | 0.62 | 4,720 | 7,590 | 759 |
| hp_lehninger_hpc3, default, E ≤ 1 | default rule, default fit | 0.51 | 389 | 759 | 759 |
| hp_lehninger_hpc3, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 1.07 | 8,124 | 7,590 | 759 |
| hp_lehninger_hpc3, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 1.47 | 1,119 | 759 | 759 |
| hp_lehninger_hpc3, pair, E ≤ 10 | the rule `pair`, default fit | 0.93 | 7,077 | 7,590 | 759 |
| hp_lehninger_hpc3, pair, E ≤ 1 | the rule `pair`, default fit | 0.76 | 574 | 759 | 759 |
| hp_lehninger_hpc3, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.70 | 5,351 | 7,590 | 759 |
| hp_lehninger_hpc3, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.57 | 434 | 759 | 759 |
| hp_lehninger_hpc3, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.67 | 5,071 | 7,590 | 759 |
| hp_lehninger_hpc3, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.55 | 414 | 759 | 759 |
| hp_lehninger_hpc3, auto, E ≤ 10 | automatic closed form | 0.62 | 4,720 | 7,590 | 759 |
| hp_lehninger_hpc3, auto, E ≤ 1 | automatic closed form | 0.51 | 389 | 759 | 759 |
| hp_lehninger_hpc3, area, E ≤ 10 | search area by score length | 0.65 | 4,920 | 7,590 | 759 |
| hp_lehninger_hpc3, area, E ≤ 1 | search area by score length | 0.64 | 482 | 759 | 759 |
| hp_lehninger_hpc3, filter, E ≤ 10 | fit with the search's k-mer filter | 0.65 | 4,964 | 7,590 | 759 |
| hp_lehninger_hpc3, filter, E ≤ 1 | fit with the search's k-mer filter | 0.54 | 407 | 759 | 759 |
| hp_pbotc_1st_ed2, default, E ≤ 10 | default rule, default fit | 0.86 | 6,520 | 7,590 | 759 |
| hp_pbotc_1st_ed2, default, E ≤ 1 | default rule, default fit | 0.96 | 726 | 759 | 759 |
| hp_pbotc_1st_ed2, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.96 | 7,280 | 7,590 | 759 |
| hp_pbotc_1st_ed2, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.92 | 702 | 759 | 759 |
| hp_pbotc_1st_ed2, pair, E ≤ 10 | the rule `pair`, default fit | 0.87 | 6,581 | 7,590 | 759 |
| hp_pbotc_1st_ed2, pair, E ≤ 1 | the rule `pair`, default fit | 0.91 | 690 | 759 | 759 |
| hp_pbotc_1st_ed2, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.85 | 6,419 | 7,590 | 759 |
| hp_pbotc_1st_ed2, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.71 | 540 | 759 | 759 |
| hp_pbotc_1st_ed2, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.89 | 6,720 | 7,590 | 759 |
| hp_pbotc_1st_ed2, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.98 | 743 | 759 | 759 |
| hp_pbotc_1st_ed2, auto, E ≤ 10 | automatic closed form | 0.86 | 6,520 | 7,590 | 759 |
| hp_pbotc_1st_ed2, auto, E ≤ 1 | automatic closed form | 0.96 | 726 | 759 | 759 |
| hp_pbotc_1st_ed2, area, E ≤ 10 | search area by score length | 0.85 | 6,429 | 7,590 | 759 |
| hp_pbotc_1st_ed2, area, E ≤ 1 | search area by score length | 0.99 | 752 | 759 | 759 |
| hp_pbotc_1st_ed2, filter, E ≤ 10 | fit with the search's k-mer filter | 0.89 | 6,759 | 7,590 | 759 |
| hp_pbotc_1st_ed2, filter, E ≤ 1 | fit with the search's k-mer filter | 1.00 | 756 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, default, E ≤ 10 | default rule, default fit | 0.77 | 5,843 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, default, E ≤ 1 | default rule, default fit | 0.61 | 463 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 1.17 | 8,898 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 1.69 | 1,284 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, pair, E ≤ 10 | the rule `pair`, default fit | 0.81 | 6,143 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, pair, E ≤ 1 | the rule `pair`, default fit | 0.77 | 583 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.84 | 6,377 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.75 | 568 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.82 | 6,257 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.66 | 499 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, auto, E ≤ 10 | automatic closed form | 0.77 | 5,843 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, auto, E ≤ 1 | automatic closed form | 0.61 | 463 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, area, E ≤ 10 | search area by score length | 0.79 | 6,004 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, area, E ≤ 1 | search area by score length | 0.63 | 481 | 759 | 759 |
| hp_pbotc_1st_ed_hpc3, filter, E ≤ 10 | fit with the search's k-mer filter | 0.81 | 6,175 | 7,590 | 759 |
| hp_pbotc_1st_ed_hpc3, filter, E ≤ 1 | fit with the search's k-mer filter | 0.71 | 537 | 759 | 759 |
| polarity4, default, E ≤ 10 | default rule, default fit | 0.00 | 0 | 7,590 | 759 |
| polarity4, default, E ≤ 1 | default rule, default fit | 0.00 | 0 | 759 | 759 |
| polarity4, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.66 | 5,009 | 7,590 | 759 |
| polarity4, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.59 | 451 | 759 | 759 |
| polarity4, pair, E ≤ 10 | the rule `pair`, default fit | 0.07 | 526 | 7,590 | 759 |
| polarity4, pair, E ≤ 1 | the rule `pair`, default fit | 0.01 | 9 | 759 | 759 |
| polarity4, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.00 | 0 | 7,590 | 759 |
| polarity4, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.00 | 0 | 759 | 759 |
| polarity4, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.00 | 0 | 7,590 | 759 |
| polarity4, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.00 | 0 | 759 | 759 |
| polarity4, auto, E ≤ 10 | automatic closed form | 0.00 | 0 | 7,590 | 759 |
| polarity4, auto, E ≤ 1 | automatic closed form | 0.00 | 0 | 759 | 759 |
| polarity4, area, E ≤ 10 | search area by score length | 0.00 | 0 | 7,590 | 759 |
| polarity4, area, E ≤ 1 | search area by score length | 0.00 | 0 | 759 | 759 |
| polarity4, filter, E ≤ 10 | fit with the search's k-mer filter | 0.00 | 0 | 7,590 | 759 |
| polarity4, filter, E ≤ 1 | fit with the search's k-mer filter | 0.00 | 0 | 759 | 759 |
| aro_hyd_chg_pol4, default, E ≤ 10 | default rule, default fit | 0.70 | 5,337 | 7,590 | 759 |
| aro_hyd_chg_pol4, default, E ≤ 1 | default rule, default fit | 0.56 | 424 | 759 | 759 |
| aro_hyd_chg_pol4, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.89 | 6,718 | 7,590 | 759 |
| aro_hyd_chg_pol4, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.99 | 750 | 759 | 759 |
| aro_hyd_chg_pol4, pair, E ≤ 10 | the rule `pair`, default fit | 0.74 | 5,602 | 7,590 | 759 |
| aro_hyd_chg_pol4, pair, E ≤ 1 | the rule `pair`, default fit | 0.67 | 508 | 759 | 759 |
| aro_hyd_chg_pol4, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.78 | 5,929 | 7,590 | 759 |
| aro_hyd_chg_pol4, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.67 | 511 | 759 | 759 |
| aro_hyd_chg_pol4, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.75 | 5,715 | 7,590 | 759 |
| aro_hyd_chg_pol4, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.58 | 442 | 759 | 759 |
| aro_hyd_chg_pol4, auto, E ≤ 10 | automatic closed form | 0.32 | 2,391 | 7,590 | 759 |
| aro_hyd_chg_pol4, auto, E ≤ 1 | automatic closed form | 0.35 | 266 | 759 | 759 |
| aro_hyd_chg_pol4, area, E ≤ 10 | search area by score length | 0.70 | 5,295 | 7,590 | 759 |
| aro_hyd_chg_pol4, area, E ≤ 1 | search area by score length | 0.55 | 421 | 759 | 759 |
| aro_hyd_chg_pol4, filter, E ≤ 10 | fit with the search's k-mer filter | 0.82 | 6,217 | 7,590 | 759 |
| aro_hyd_chg_pol4, filter, E ≤ 1 | fit with the search's k-mer filter | 0.73 | 554 | 759 | 759 |
| aro_hyd_arg_chg_pol5, default, E ≤ 10 | default rule, default fit | 0.73 | 5,525 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, default, E ≤ 1 | default rule, default fit | 0.58 | 440 | 759 | 759 |
| aro_hyd_arg_chg_pol5, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.83 | 6,300 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.82 | 626 | 759 | 759 |
| aro_hyd_arg_chg_pol5, pair, E ≤ 10 | the rule `pair`, default fit | 0.71 | 5,397 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, pair, E ≤ 1 | the rule `pair`, default fit | 0.61 | 461 | 759 | 759 |
| aro_hyd_arg_chg_pol5, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.77 | 5,876 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.64 | 489 | 759 | 759 |
| aro_hyd_arg_chg_pol5, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.79 | 6,019 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.61 | 463 | 759 | 759 |
| aro_hyd_arg_chg_pol5, auto, E ≤ 10 | automatic closed form | 0.29 | 2,185 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, auto, E ≤ 1 | automatic closed form | 0.35 | 265 | 759 | 759 |
| aro_hyd_arg_chg_pol5, area, E ≤ 10 | search area by score length | 0.72 | 5,489 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, area, E ≤ 1 | search area by score length | 0.58 | 443 | 759 | 759 |
| aro_hyd_arg_chg_pol5, filter, E ≤ 10 | fit with the search's k-mer filter | 0.74 | 5,652 | 7,590 | 759 |
| aro_hyd_arg_chg_pol5, filter, E ≤ 1 | fit with the search's k-mer filter | 0.59 | 449 | 759 | 759 |
| wwmj5, default, E ≤ 10 | default rule, default fit | 0.67 | 5,049 | 7,590 | 759 |
| wwmj5, default, E ≤ 1 | default rule, default fit | 0.60 | 458 | 759 | 759 |
| wwmj5, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.96 | 7,257 | 7,590 | 759 |
| wwmj5, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 1.17 | 888 | 759 | 759 |
| wwmj5, pair, E ≤ 10 | the rule `pair`, default fit | 0.79 | 6,017 | 7,590 | 759 |
| wwmj5, pair, E ≤ 1 | the rule `pair`, default fit | 0.59 | 446 | 759 | 759 |
| wwmj5, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.72 | 5,454 | 7,590 | 759 |
| wwmj5, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.64 | 484 | 759 | 759 |
| wwmj5, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.73 | 5,571 | 7,590 | 759 |
| wwmj5, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.67 | 506 | 759 | 759 |
| wwmj5, auto, E ≤ 10 | automatic closed form | 0.26 | 1,944 | 7,590 | 759 |
| wwmj5, auto, E ≤ 1 | automatic closed form | 0.26 | 196 | 759 | 759 |
| wwmj5, area, E ≤ 10 | search area by score length | 0.66 | 5,023 | 7,590 | 759 |
| wwmj5, area, E ≤ 1 | search area by score length | 0.60 | 458 | 759 | 759 |
| wwmj5, filter, E ≤ 10 | fit with the search's k-mer filter | 0.00 | 2 | 7,590 | 759 |
| wwmj5, filter, E ≤ 1 | fit with the search's k-mer filter | 0.00 | 0 | 759 | 759 |
| gbmr7, default, E ≤ 10 | default rule, default fit | 0.00 | 0 | 7,590 | 759 |
| gbmr7, default, E ≤ 1 | default rule, default fit | 0.00 | 0 | 759 | 759 |
| gbmr7, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.00 | 2 | 7,590 | 759 |
| gbmr7, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.00 | 0 | 759 | 759 |
| gbmr7, pair, E ≤ 10 | the rule `pair`, default fit | 1.35 | 10,233 | 7,590 | 759 |
| gbmr7, pair, E ≤ 1 | the rule `pair`, default fit | 1.29 | 981 | 759 | 759 |
| gbmr7, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.00 | 0 | 7,590 | 759 |
| gbmr7, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.00 | 0 | 759 | 759 |
| gbmr7, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.00 | 0 | 7,590 | 759 |
| gbmr7, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.00 | 0 | 759 | 759 |
| gbmr7, auto, E ≤ 10 | automatic closed form | 0.00 | 0 | 7,590 | 759 |
| gbmr7, auto, E ≤ 1 | automatic closed form | 0.00 | 0 | 759 | 759 |
| gbmr7, area, E ≤ 10 | search area by score length | 0.00 | 0 | 7,590 | 759 |
| gbmr7, area, E ≤ 1 | search area by score length | 0.00 | 0 | 759 | 759 |
| gbmr7, filter, E ≤ 10 | fit with the search's k-mer filter | 0.00 | 0 | 7,590 | 759 |
| gbmr7, filter, E ≤ 1 | fit with the search's k-mer filter | 0.00 | 0 | 759 | 759 |
| funcgroups8, default, E ≤ 10 | default rule, default fit | 0.11 | 821 | 7,590 | 759 |
| funcgroups8, default, E ≤ 1 | default rule, default fit | 0.02 | 18 | 759 | 759 |
| funcgroups8, shuffled, E ≤ 10 | default rule, fit on shuffled sequences | 0.44 | 3,311 | 7,590 | 759 |
| funcgroups8, shuffled, E ≤ 1 | default rule, fit on shuffled sequences | 0.67 | 508 | 759 | 759 |
| funcgroups8, pair, E ≤ 10 | the rule `pair`, default fit | 0.18 | 1,391 | 7,590 | 759 |
| funcgroups8, pair, E ≤ 1 | the rule `pair`, default fit | 0.12 | 90 | 759 | 759 |
| funcgroups8, scaled, E ≤ 10 | the rule `region-scaled`, default fit | 0.10 | 764 | 7,590 | 759 |
| funcgroups8, scaled, E ≤ 1 | the rule `region-scaled`, default fit | 0.02 | 14 | 759 | 759 |
| funcgroups8, mink1, E ≤ 10 | default rule and fit, one shared k-mer | 0.15 | 1,148 | 7,590 | 759 |
| funcgroups8, mink1, E ≤ 1 | default rule and fit, one shared k-mer | 0.03 | 19 | 759 | 759 |
| funcgroups8, auto, E ≤ 10 | automatic closed form | 0.21 | 1,571 | 7,590 | 759 |
| funcgroups8, auto, E ≤ 1 | automatic closed form | 0.25 | 188 | 759 | 759 |
| funcgroups8, area, E ≤ 10 | search area by score length | 0.11 | 812 | 7,590 | 759 |
| funcgroups8, area, E ≤ 1 | search area by score length | 0.02 | 17 | 759 | 759 |
| funcgroups8, filter, E ≤ 10 | fit with the search's k-mer filter | 0.30 | 2,298 | 7,590 | 759 |
| funcgroups8, filter, E ≤ 1 | fit with the search's k-mer filter | 0.12 | 92 | 759 | 759 |
| sdm12, auto, E ≤ 10 | automatic closed form | 0.03 | 214 | 7,590 | 759 |
| sdm12, auto, E ≤ 1 | automatic closed form | 0.12 | 92 | 759 | 759 |
| mmseqs12, auto, E ≤ 10 | automatic closed form | 0.01 | 39 | 7,590 | 759 |
| mmseqs12, auto, E ≤ 1 | automatic closed form | 0.04 | 33 | 759 | 759 |
| wass14, auto, E ≤ 10 | automatic closed form | 0.00 | 3 | 7,590 | 759 |
| wass14, auto, E ≤ 1 | automatic closed form | 0.00 | 3 | 759 | 759 |
| hsdm17, auto, E ≤ 10 | automatic closed form | 0.00 | 8 | 7,590 | 759 |
| hsdm17, auto, E ≤ 1 | automatic closed form | 0.01 | 7 | 759 | 759 |
| uniprot18, auto, E ≤ 10 | automatic closed form | 0.00 | 0 | 7,590 | 759 |
| uniprot18, auto, E ≤ 1 | automatic closed form | 0.00 | 0 | 759 | 759 |
| massspec18, auto, E ≤ 10 | automatic closed form | 0.00 | 0 | 7,590 | 759 |
| massspec18, auto, E ≤ 1 | automatic closed form | 0.00 | 0 | 759 | 759 |

</details>

Every drawn value, printed or not, with its counts and its source row: `tables/drawn_values/S1a.csv`, `tables/drawn_values/S1b.csv`, `tables/drawn_values/S1c.csv`.

**Not measured**

- S1a: calibrations 2 and 3 for the entries marked so, and calibration 7 for `gbmr4`: no search was run on 25 December 2026.
- S1c: `cys2` was run with the default only. Calibration 3 (closed form) belongs to `protein20`, and calibration 7 (draws) was not run. The other six alphabets with no fit have numbers only under calibration 8, which fits no line for them. Reasons: `tables/part_b_by_calibration_not_run.csv`.
- `cys2`, `sdm12`, `mmseqs12`, `wass14`, `hsdm17`, `uniprot18` and `massspec18`, "not measured (no fit)": the index log says the chance regions of the 200 calibration proteins were too few, or fell in too few score steps, to fit a line, so there is no default calibration to test. The log's own words are in `tables/part_b_not_run.csv`.

## Figure S2. Found over expected against the E-value cutoff.

**What the marks are**

- An **E-value** is the number of chance matches expected with a score this good.
- **Found over expected** is the number of query-target pairs whose lowest region E-value is at or below a cutoff, divided by cutoff × number of queries. 1 means the E-values are right. Below 1 they are too high (kmerseek understates its hits). Above 1 they are too low.
- **HP** is the kmerseek setting with the alphabet `hp_lehninger2` (two classes, hydrophobic and polar) and k-mers of 15 residues. `gbmr4` has four classes and k = 10. `protein20` is the 20 amino acids and k = 5.
- ***K*** and ***r*<sub>database</sub>** are the two constants that turn a raw score into an E-value. The **default fit** reads them from a line fitted to the chance regions of 200 database proteins.
- A **rule** says from where the chance of two positions matching is counted. **The rule `pair`** counts it from the two whole proteins. **The rule `region-scaled`** counts it from each region's own matching positions, scaled by how alike the two proteins' class shares are. **The default rule** (`region-length-scaled`) does the same, and scales less as the region grows.
- The **closed form** computes *K* from the database's class shares and sets *r*<sub>database</sub> to 1. No line is fitted.
- A **calibration draw** is the random choice of 200 database proteins for the fit; a seed (1 to 4) names it.
- **Shuffled** proteins keep each protein's length and how often each pair of neighbouring residues occurs. They have no true relatives, so every pair found is a chance match.
- Measured: default rule, default fit.
- Measured: the rule `pair`, default fit.
- Measured: the rule `region-scaled`, default fit.
- Measured: default rule, fit on shuffled sequences.
- Measured: default rule, closed form.
- Measured: the rule `pair`, closed form.
- Measured: the rule `region-scaled`, closed form.
- Measured: default rule and fit, one shared k-mer.
- Measured: automatic closed form †.
- Measured: search area by score length †.
- Measured: fit with the search's k-mer filter †.
- Computed: default search scored with another calibration draw (seed 2, 3 or 4).
- Computed: what right E-values would read.
- Computed: approximate 95% range.
- This value is above 1.25.
- Found over expected 0.8 to 1.25.
- Found over expected = 1.
- The limit 1.25.
- † measured by this pull request.
- Not measured: no search, or no default calibration.
- In panel d a number printed inside a panel belongs to a mark below 0.1. Its pair count is in the count table.
- Marks of one search are joined by a thin line. Searches are set side by side at each cutoff so that marks do not hide each other.
- A value outside 0.1 to 4 sits at the edge with an arrow and its number.

**What to see**

`gbmr4` with the default calibration reads 0.91, 0.72, 0.54, 0.66 at cutoffs 100, 10, 1 and 0.1 (the last from 25 pairs). The rule `pair` rises from 0.82 to 1.26 (24 pairs) and gets a red ring. HP with the default calibration falls slowly: 0.74, 0.69, 0.66, 0.57. `protein20` with its default fit swings from 0.81 to 0.15 between two neighbouring cutoffs.

**Measured or computed, and from which table**

- Marks without †: measured, `found_over_expected_all_runs.csv`, column `found_over_expected`, 25 December 2026, kmerseek 0.6.1, commit `3eb942c`.
- Short level lines: computed, `experiment-critic/found_over_expected_under_other_draws.csv`.
- Open circles: computed, `comparisons/overview_by_setting_query_kind_rule_fit.csv`, column `model_step_factor`, for the default rule with the closed form.
- 95% ranges: computed, (found ± 1.96 × √found) / expected.
- Marks with †: measured, `part_b_found_over_expected.csv`, same columns.
- † Part B, measured by this pull request: 2026-12-26, kmerseek 0.6.1, commit `3eb942c`. Queries: every 8th protein. `shuffle_fasta_2mer.py` made the shuffled ones (seed 1).
- † Calibration 8 (automatic closed form), measured by this pull request: 2026-12-26, branch `claude/evalue-closed-form-k-562bfc`, commit `4cfd49b`, index flag `--ka-constants`. It uses the closed form only where the range of the fitted line holds fewer than 4 raw scores, and keeps the fitted line elsewhere. HP and `gbmr4` keep the fitted line and `protein20` gets the closed form (`tables/part_b_logs/`, the files ending in `auto.log`).
- † Calibration 9 (search area by score length), measured by this pull request: 2026-12-26, branch `claude/evalue-search-area-7b091c`, commit `9bb0c9c`, index flag `--ka-area`.
- † Calibration 10 (fit with the search's k-mer filter), measured by this pull request: 2026-12-26, branch `claude/evalue-fit-kmer-filter-a58e5f`, commit `58d7f32`, index flag `--ka-min-shared-kmers`.

<details><summary>Counts behind the numbers of S2</summary>

| Place in the figure | Mark | Ratio | Pairs found | Pairs expected | Queries |
|---|---|--:|--:|--:|--:|
| HP, 1. default, E ≤ 100 | default rule, default fit | 0.74 | 55,955 | 75,900 | 759 |
| HP, 1. default, E ≤ 10 | default rule, default fit | 0.69 | 5,236 | 7,590 | 759 |
| HP, 1. default, E ≤ 1 | default rule, default fit | 0.66 | 498 | 759 | 759 |
| HP, 1. default, E ≤ 0.1 | default rule, default fit | 0.57 | 43 | 75.9 | 759 |
| gbmr4, 1. default, E ≤ 100 | default rule, default fit | 0.91 | 34,645 | 38,000 | 380 |
| gbmr4, 1. default, E ≤ 10 | default rule, default fit | 0.72 | 2,722 | 3,800 | 380 |
| gbmr4, 1. default, E ≤ 1 | default rule, default fit | 0.54 | 207 | 380 | 380 |
| gbmr4, 1. default, E ≤ 0.1 | default rule, default fit | 0.66 | 25 | 38 | 380 |
| gbmr4, 4. the rule `pair`, E ≤ 100 | the rule `pair`, default fit | 0.82 | 15,540 | 19,000 | 190 |
| gbmr4, 4. the rule `pair`, E ≤ 0.1 | the rule `pair`, default fit | 1.26 | 24 | 19 | 190 |
| protein20, 1. default, E ≤ 10 | default rule, default fit | 0.81 | 49,025 | 60,670 | 6,067 |
| protein20, 1. default, E ≤ 1 | default rule, default fit | 0.15 | 903 | 6,067 | 6,067 |
| protein20, 1. default, E ≤ 0.1 | default rule, default fit | 0.02 | 12 | 606.7 | 6,067 |
| protein20, 7. draw 4, E ≤ 1 | default search scored with another calibration draw (seed 2, 3 or 4) | 0.01 | 68 | 6,067 | 6,067 |
| protein20, 7. draw 4, E ≤ 0.1 | default search scored with another calibration draw (seed 2, 3 or 4) | 0.00 | 0 | 606.7 | 6,067 |
| protein20, 4. the rule `pair`, E ≤ 0.1 | the rule `pair`, default fit | 0.08 | 51 | 606.7 | 6,067 |
| protein20, 6. one shared k-mer, E ≤ 0.1 | default rule and fit, one shared k-mer | 0.02 | 12 | 606.7 | 6,067 |
| protein20, 9. search area by score length, E ≤ 0.1 | search area by score length | 0.05 | 4 | 75.9 | 759 |
| protein20, 10. fit with the search's k-mer filter, E ≤ 0.1 | fit with the search's k-mer filter | 0.05 | 4 | 75.9 | 759 |
| polarity4, E ≤ 100 | default rule, default fit | 0.00 | 7 | 75,900 | 759 |
| polarity4, E ≤ 10 | default rule, default fit | 0.00 | 0 | 7,590 | 759 |
| polarity4, E ≤ 1 | default rule, default fit | 0.00 | 0 | 759 | 759 |
| polarity4, E ≤ 0.1 | default rule, default fit | 0.00 | 0 | 75.9 | 759 |
| gbmr7, E ≤ 100 | default rule, default fit | 0.00 | 0 | 75,900 | 759 |
| gbmr7, E ≤ 10 | default rule, default fit | 0.00 | 0 | 7,590 | 759 |
| gbmr7, E ≤ 1 | default rule, default fit | 0.00 | 0 | 759 | 759 |
| gbmr7, E ≤ 0.1 | default rule, default fit | 0.00 | 0 | 75.9 | 759 |
| funcgroups8, E ≤ 1 | default rule, default fit | 0.02 | 18 | 759 | 759 |
| funcgroups8, E ≤ 0.1 | default rule, default fit | 0.00 | 0 | 75.9 | 759 |

</details>

Every drawn value, printed or not, with its counts and its source row: `tables/drawn_values/S2.csv`.

**Not measured**

- Panels a to c: calibrations 2 and 3 where a panel has no such mark, and calibration 7 for `gbmr4`.
- `cys2`, `sdm12`, `mmseqs12`, `wass14`, `hsdm17`, `uniprot18` and `massspec18`, "not measured (no fit)": the index log says the chance regions of the 200 calibration proteins were too few, or fell in too few score steps, to fit a line, so there is no default calibration to test. The log's own words are in `tables/part_b_not_run.csv`.

## Figure S3. Found over expected by query length, at E ≤ 10.

**What the marks are**

- An **E-value** is the number of chance matches expected with a score this good.
- **Found over expected** is the number of query-target pairs whose lowest region E-value is at or below a cutoff, divided by cutoff × number of queries. 1 means the E-values are right. Below 1 they are too high (kmerseek understates its hits). Above 1 they are too low.
- **HP** is the kmerseek setting with the alphabet `hp_lehninger2` (two classes, hydrophobic and polar) and k-mers of 15 residues. `gbmr4` has four classes and k = 10. `protein20` is the 20 amino acids and k = 5.
- ***K*** and ***r*<sub>database</sub>** are the two constants that turn a raw score into an E-value. The **default fit** reads them from a line fitted to the chance regions of 200 database proteins.
- A **rule** says from where the chance of two positions matching is counted. **The rule `pair`** counts it from the two whole proteins. **The rule `region-scaled`** counts it from each region's own matching positions, scaled by how alike the two proteins' class shares are. **The default rule** (`region-length-scaled`) does the same, and scales less as the region grows.
- The **closed form** computes *K* from the database's class shares and sets *r*<sub>database</sub> to 1. No line is fitted.
- **Shuffled** proteins keep each protein's length and how often each pair of neighbouring residues occurs. They have no true relatives, so every pair found is a chance match.
- Measured: default rule, default fit.
- Measured: the rule `pair`, default fit.
- Measured: the rule `region-scaled`, default fit.
- Measured: default rule, fit on shuffled sequences.
- Measured: default rule, closed form.
- Measured: the rule `pair`, closed form.
- Measured: the rule `region-scaled`, closed form.
- Measured: default rule and fit, one shared k-mer.
- Measured: automatic closed form †.
- Measured: search area by score length †.
- Measured: fit with the search's k-mer filter †.
- Computed: approximate 95% range.
- This value is above 1.25.
- Found over expected 0.8 to 1.25.
- Found over expected = 1.
- The limit 1.25.
- † measured by this pull request.
- Not measured: no search, or no default calibration.
- Series are offset a little sideways inside each length group so that marks do not hide each other. The offset has no meaning.
- In panel d the left mark of each two is E ≤ 10 and the right one E ≤ 1.
- In panel e a number printed inside a panel belongs to a mark below 0.1. Its pair count is in the count table.
- In panel e the ticks 150, 300 and 500 are the borders between the same four length groups.

**What to see**

Short queries are the most understated. HP with the default calibration reads 0.43, 0.66, 0.76, 0.76 from the shortest group to the longest. The rule `pair` makes this steeper: 0.50, 0.84, 0.99, 1.23. Panel d cuts long shuffled proteins into pieces. The uncut proteins read 1.09 at E ≤ 10 and 1.03 at E ≤ 1. Their 100-residue pieces read 0.58 and 0.52. The same residues in shorter queries read lower, so query length itself lowers the ratio.

**Measured or computed, and from which table**

- Marks without †: measured, `found_over_expected_all_runs.csv`, column `found_over_expected`, 25 December 2026, kmerseek 0.6.1, commit `3eb942c`. Rows by `query_length_group`.
- Panel d: measured, `experiment-critic/cut_pieces_against_whole_proteins.csv`, column `found_over_expected`, 25 December 2026, kmerseek 0.6.1, commit `3eb942c`. Its ranges are that file's `poisson95_low` and `poisson95_high`.
- Ranges in the other panels: computed, (found ± 1.96 × √found) / expected.
- Marks with †: measured, `part_b_found_over_expected.csv`, same columns.
- † Part B, measured by this pull request: 2026-12-26, kmerseek 0.6.1, commit `3eb942c`. Queries: every 8th protein. `shuffle_fasta_2mer.py` made the shuffled ones (seed 1).
- † Calibration 8 (automatic closed form), measured by this pull request: 2026-12-26, branch `claude/evalue-closed-form-k-562bfc`, commit `4cfd49b`, index flag `--ka-constants`. It uses the closed form only where the range of the fitted line holds fewer than 4 raw scores, and keeps the fitted line elsewhere. HP and `gbmr4` keep the fitted line and `protein20` gets the closed form (`tables/part_b_logs/`, the files ending in `auto.log`).
- † Calibration 9 (search area by score length), measured by this pull request: 2026-12-26, branch `claude/evalue-search-area-7b091c`, commit `9bb0c9c`, index flag `--ka-area`.
- † Calibration 10 (fit with the search's k-mer filter), measured by this pull request: 2026-12-26, branch `claude/evalue-fit-kmer-filter-a58e5f`, commit `58d7f32`, index flag `--ka-min-shared-kmers`.

<details><summary>Counts behind the numbers of S3</summary>

| Place in the figure | Mark | Ratio | Pairs found | Pairs expected | Queries |
|---|---|--:|--:|--:|--:|
| HP, 1. default, under 150 | default rule, default fit | 0.43 | 448 | 1,050 | 105 |
| HP, 1. default, 150-299 | default rule, default fit | 0.66 | 1,119 | 1,700 | 170 |
| HP, 1. default, 300-499 | default rule, default fit | 0.76 | 1,459 | 1,930 | 193 |
| HP, 1. default, 500+ | default rule, default fit | 0.76 | 2,210 | 2,910 | 291 |
| HP, 4. the rule `pair`, under 150 | the rule `pair`, default fit | 0.50 | 529 | 1,050 | 105 |
| HP, 4. the rule `pair`, 150-299 | the rule `pair`, default fit | 0.84 | 1,431 | 1,700 | 170 |
| HP, 4. the rule `pair`, 300-499 | the rule `pair`, default fit | 0.99 | 1,903 | 1,930 | 193 |
| HP, 4. the rule `pair`, 500+ | the rule `pair`, default fit | 1.23 | 3,574 | 2,910 | 291 |
| HP, whole, 500+ (uncut), E ≤ 10 | default rule, default fit | 1.09 | 727 | 670 | 67 |
| HP, 100-residue pieces, E ≤ 10 | default rule, default fit | 0.58 | 2,591 | 4,480 | 448 |
| HP, whole, 500+ (uncut), E ≤ 1 | default rule, default fit | 1.03 | 69 | 67 | 67 |
| HP, 100-residue pieces, E ≤ 1 | default rule, default fit | 0.52 | 232 | 448 | 448 |
| polarity4, under 150 | default rule, default fit | 0.00 | 0 | 1,190 | 119 |
| polarity4, 150-299 | default rule, default fit | 0.00 | 0 | 1,520 | 152 |
| polarity4, 300-499 | default rule, default fit | 0.00 | 0 | 1,950 | 195 |
| polarity4, 500+ | default rule, default fit | 0.00 | 0 | 2,930 | 293 |
| gbmr7, under 150 | default rule, default fit | 0.00 | 0 | 1,190 | 119 |
| gbmr7, 150-299 | default rule, default fit | 0.00 | 0 | 1,520 | 152 |
| gbmr7, 300-499 | default rule, default fit | 0.00 | 0 | 1,950 | 195 |
| gbmr7, 500+ | default rule, default fit | 0.00 | 0 | 2,930 | 293 |
| funcgroups8, 500+ | default rule, default fit | 0.07 | 216 | 2,930 | 293 |

</details>

Every drawn value, printed or not, with its counts and its source row: `tables/drawn_values/S3.csv`.

**Not measured**

- Panels a to c: calibrations 2 and 3 where a panel has no such mark.
- Panel d: only HP with the default calibration was cut into pieces.
- `cys2`, `sdm12`, `mmseqs12`, `wass14`, `hsdm17`, `uniprot18` and `massspec18`, "not measured (no fit)": the index log says the chance regions of the 200 calibration proteins were too few, or fell in too few score steps, to fit a line, so there is no default calibration to test. The log's own words are in `tables/part_b_not_run.csv`.

## Figure S4. Kinds of query under the three rules for the chance match rate.

**What the marks are**

- An **E-value** is the number of chance matches expected with a score this good.
- **Found over expected** is the number of query-target pairs whose lowest region E-value is at or below a cutoff, divided by cutoff × number of queries. 1 means the E-values are right. Below 1 they are too high (kmerseek understates its hits). Above 1 they are too low.
- **HP** is the kmerseek setting with the alphabet `hp_lehninger2` (two classes, hydrophobic and polar) and k-mers of 15 residues. `gbmr4` has four classes and k = 10. `protein20` is the 20 amino acids and k = 5.
- ***K*** and ***r*<sub>database</sub>** are the two constants that turn a raw score into an E-value. The **default fit** reads them from a line fitted to the chance regions of 200 database proteins.
- A **rule** says from where the chance of two positions matching is counted. **The rule `pair`** counts it from the two whole proteins. **The rule `region-scaled`** counts it from each region's own matching positions, scaled by how alike the two proteins' class shares are. **The default rule** (`region-length-scaled`) does the same, and scales less as the region grows.
- **Shuffled** proteins keep each protein's length and how often each pair of neighbouring residues occurs. They have no true relatives, so every pair found is a chance match.
- Measured: default rule, default fit.
- Measured: the rule `pair`, default fit.
- Measured: the rule `region-scaled`, default fit.
- Computed: approximate 95% range.
- This value is above 1.25.
- Found over expected 0.8 to 1.25.
- Found over expected = 1.
- The limit 1.25.
- Not measured: no search, or no default calibration.
- **Reversed** proteins are real proteins read back to front. **No shared annotation** leaves out every pair that the report's loosest check of shared annotation marked as possible relatives (the columns ending in `not_loose`).
- In each row the three upper marks are E ≤ 10 and the three lower marks E ≤ 1.

**What to see**

On shuffled yeast the rule `pair` looks right. On reversed real yeast it reads 1.40 where the default rule reads 0.77 and the rule `region-scaled` 1.00. Pairs of two membrane proteins with no shared annotation read 4.49 at E ≤ 10 and 6.27 at E ≤ 1 under the rule `pair`: its E-values are several times too low there. The rule `region-scaled` also fails for them: 1.90 and 2.38. The default rule reads 1.06 and 1.19.

**Measured or computed, and from which table**

- Shuffled, random and reversed queries: measured, `found_over_expected_all_runs.csv`, 25 December 2026, kmerseek 0.6.1, commit `3eb942c`.
- Real yeast, pairs with no shared annotation: measured, `homolog-labels/real.hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv` and the files `realpair` and `realscaled` beside it, column `found_over_expected_not_loose`.
- The two groups of those pairs: measured, `p3b/membrane_pairs_real_and_reversed.tsv`, columns `both_membrane_found_over_expected` and `other_found_over_expected`. The ranges of the membrane pairs are that file's `both_membrane_low95` and `both_membrane_high95`. Expected pairs there are the file's own, for that group of pairs only.
- Other 95% ranges: computed, (found ± 1.96 × √found) / expected.

<details><summary>Counts behind the numbers of S4</summary>

| Place in the figure | Mark | Ratio | Pairs found | Pairs expected | Queries |
|---|---|--:|--:|--:|--:|
| HP, reversed real yeast, E ≤ 10 | default rule, default fit | 0.77 | 5,844 | 7,590 | 759 |
| HP, reversed real yeast, E ≤ 10 | the rule `pair`, default fit | 1.40 | 10,646 | 7,590 | 759 |
| HP, reversed real yeast, E ≤ 10 | the rule `region-scaled`, default fit | 1.00 | 7,624 | 7,590 | 759 |
| HP, of those: pairs of two membrane proteins, E ≤ 10 | default rule, default fit | 1.06 | 453 | 429.202 | 759 |
| HP, of those: pairs of two membrane proteins, E ≤ 10 | the rule `pair`, default fit | 4.49 | 1,925 | 429.202 | 759 |
| HP, of those: pairs of two membrane proteins, E ≤ 10 | the rule `region-scaled`, default fit | 1.90 | 816 | 429.202 | 759 |
| HP, of those: pairs of two membrane proteins, E ≤ 1 | default rule, default fit | 1.19 | 51 | 42.9202 | 759 |
| HP, of those: pairs of two membrane proteins, E ≤ 1 | the rule `pair`, default fit | 6.27 | 269 | 42.9202 | 759 |
| HP, of those: pairs of two membrane proteins, E ≤ 1 | the rule `region-scaled`, default fit | 2.38 | 102 | 42.9202 | 759 |

</details>

Every drawn value, printed or not, with its counts and its source row: `tables/drawn_values/S4.csv`.

**Not measured**

- HP, random queries, the rule `region-scaled`: no search was run.
- `gbmr4`: only shuffled and reversed queries were searched.
- The 21 other alphabets are not in this figure.

## Figure S5. Fitted *K* and *r*<sub>database</sub> across calibration draws, against the closed form.

**What the marks are**

- An **E-value** is the number of chance matches expected with a score this good.
- **HP** is the kmerseek setting with the alphabet `hp_lehninger2` (two classes, hydrophobic and polar) and k-mers of 15 residues. `gbmr4` has four classes and k = 10. `protein20` is the 20 amino acids and k = 5.
- ***K*** and ***r*<sub>database</sub>** are the two constants that turn a raw score into an E-value. The **default fit** reads them from a line fitted to the chance regions of 200 database proteins.
- The **closed form** computes *K* from the database's class shares and sets *r*<sub>database</sub> to 1. No line is fitted.
- A **calibration draw** is the random choice of 200 database proteins for the fit; a seed (1 to 4) names it.
- Measured: default fit.
- Measured: fit on shuffled sequences.
- Computed: closed-form *K*.
- Computed: closed form, *r*<sub>database</sub> = 1.
- † measured by this pull request.
- Not measured: no search, or no default calibration.
- The small numbers are seeds. Marks of the fit on shuffled sequences sit a little lower so that they do not hide the others. The height has no meaning.

**What to see**

HP is steady: on E. coli, seeds 1, 3 and 4 give *K* 0.0131, 0.0171, 0.0066 and *r*<sub>database</sub> 0.946, 0.966, 0.896 (closed-form *K*: 0.1517). `protein20` is not: the same three seeds give *r*<sub>database</sub> 0.550, 0.835, 0.404 (closed-form *K*: 0.9282). Among the other alphabets the lowest *r*<sub>database</sub> are `gbmr7` (0.147), `polarity4` (0.254), `funcgroups8` (0.524). The closed form has 1.

**Measured or computed, and from which table**

- Rows of the three settings: measured, `xC/calibrations.csv`, 25 December 2026, kmerseek 0.6.1, commit `3eb942c`.
- Open circles: computed by kmerseek, column `closed_form_K_computed` of `fitted_constants_per_index.csv`, and of `part_b_fitted_constants.csv` for rows with †.
- Rows with †: measured, `part_b_fitted_constants.csv`, seed 1, database E. coli. Part B, measured by this pull request: 2026-12-26, kmerseek 0.6.1, commit `3eb942c`. Queries: every 8th protein. `shuffle_fasta_2mer.py` made the shuffled ones (seed 1).

Every drawn value, printed or not, with its counts and its source row: `tables/drawn_values/S5.csv`.

**Not measured**

- `cys2`, `sdm12`, `mmseqs12`, `wass14`, `hsdm17`, `uniprot18` and `massspec18`: no fitted constants. The reason per alphabet is in `tables/part_b_not_run.csv`.
- Draws other than those numbered were not made. Seed 4 of `protein20` on E. coli printed *K* only as "below 0.00005".

## Figure S6. `protein20`: pairs by whole raw score, against the closed form and the fitted line.

**What the marks are**

- An **E-value** is the number of chance matches expected with a score this good.
- ***K*** and ***r*<sub>database</sub>** are the two constants that turn a raw score into an E-value. The **default fit** reads them from a line fitted to the chance regions of 200 database proteins.
- The **closed form** computes *K* from the database's class shares and sets *r*<sub>database</sub> to 1. No line is fitted.
- **Shuffled** proteins keep each protein's length and how often each pair of neighbouring residues occurs. They have no true relatives, so every pair found is a chance match.
- Measured: pairs found, default rule, default fit.
- Computed: closed form (dashed line through open circles).
- Computed: line of the default fit.
- The measured count is incomplete here.
- A **raw score** is the number of matching positions less 2 per mismatch.
- Dotted area: at raw scores 5 and 6 the count of measured pairs is incomplete.

**What to see**

In panel a, at raw score 7 or more, 8,974 pairs were found. The closed form gives 12,179 and the fitted line 15,296. At 9 or more, 36 were found; the closed form gives 45.9 and the fitted line 712. So the closed form follows the counts and the fitted line is too shallow. Found over the closed form at 7 or more is 0.74. Panel c has more pairs than the closed form at high scores: at 9 or more, 63 against 21.2. The tables do not say why.

**Measured or computed, and from which table**

- All from `protein20/protein20_pairs_by_raw_score_with_lines.csv`, 25 December 2026, kmerseek 0.6.1, commit `3eb942c`.
- Measured: `pairs_found_measured`. Computed: `closed_form_pairs_in_source_table_computed` and `fitted_line_pairs_computed`.
- The indigo line is computed at the database's λ, the size in nats of one score point. kmerseek itself uses each region's own λ, so this is not kmerseek's E-value of any one region.
- Queries: shuffled yeast queries, E. coli database, 6,067; shuffled E. coli queries, yeast database, 4,403; shuffled E. coli queries, E. coli database, 4,403.

Every drawn value, printed or not, with its counts and its source row: `tables/drawn_values/S6.csv`.

**Not measured**

- Nothing is empty. A count of 0 pairs is not drawn, because a log axis has no 0: panels a and b at raw scores 11 and 12.

## Figure S7. Random proteins against a random database, where the answer should be 1.

**What the marks are**

- An **E-value** is the number of chance matches expected with a score this good.
- **Found over expected** is the number of query-target pairs whose lowest region E-value is at or below a cutoff, divided by cutoff × number of queries. 1 means the E-values are right. Below 1 they are too high (kmerseek understates its hits). Above 1 they are too low.
- **HP** is the kmerseek setting with the alphabet `hp_lehninger2` (two classes, hydrophobic and polar) and k-mers of 15 residues. `gbmr4` has four classes and k = 10. `protein20` is the 20 amino acids and k = 5.
- ***K*** and ***r*<sub>database</sub>** are the two constants that turn a raw score into an E-value. The **default fit** reads them from a line fitted to the chance regions of 200 database proteins.
- **Random** proteins keep the lengths, and their residues are drawn one by one from a proteome's residue shares.
- Measured: default rule, default fit.
- Computed: right value by whole raw score.
- Computed: approximate 95% range.
- This value is above 1.25.
- Found over expected 0.8 to 1.25.
- Found over expected = 1.
- The limit 1.25.
- Not measured: no search, or no default calibration.
- † measured by this pull request.
- The ticks 150, 300 and 500 are the borders between the four query-length groups.
- A **region** is one matched stretch. An **exact run** is a stretch of matching positions with no mismatch.

**What to see**

HP reads 0.86, 0.83, 0.73, 0.58 at cutoffs 100, 10, 1 and 0.1, and 0.51, 0.86, 0.96, 1.09 from the shortest queries to the longest. `gbmr4` reads 1.00, 0.97, 0.86, 0.62. `protein20` with its default fit reads 0.31, 1.04, 0.39, 0.10. Counted by whole raw score, `protein20` regions match the exact runs: 0.98, 0.98, 0.96, so the counting is right and the fitted line is off. The other alphabets read 0.61 to 0.97 at E ≤ 10.

**Measured or computed, and from which table**

- S7a: measured, `found_over_expected_all_runs.csv`, rows with `run` = `known`, 25 December 2026, kmerseek 0.6.1, commit `3eb942c`.
- By whole raw score: `protein20/kmerseek_files_by_raw_score.tsv`, column `regions_over_exact_runs`, a measured count of regions over a computed count of exact runs. In the count table its two columns are those two counts. The open circles are that computed count over itself, 1.
- An earlier summary gives 0.99, 1.00, 0.99 for the same comparison, from a table that is not in the zip. The zip's numbers are drawn.
- 95% ranges: computed, (found ± 1.96 × √found) / expected.
- S7b: measured, `part_b_found_over_expected.csv`, rows with `run` = `known`. Part B, measured by this pull request: 2026-12-26, kmerseek 0.6.1, commit `3eb942c`. Queries: every 8th protein. `shuffle_fasta_2mer.py` made the shuffled ones (seed 1). Random queries: seed 1. Random database: seed 2.
- Check on Part B: HP was measured again the same way and reads 0.88 here (4,838 of 5,510) against 0.83 on 25 December, and 0.67 on shuffled yeast (5,057 of 7,590) against 0.69. The random proteins and the shuffle are new draws, and every 8th protein of a file in another order picks other yeast proteins: 119 of them are under 150 residues, against 105 in December.

<details><summary>Counts behind the numbers of S7a</summary>

| Place in the figure | Mark | Ratio | Pairs found | Pairs expected | Queries |
|---|---|--:|--:|--:|--:|
| HP, pairing 1, E ≤ 100 | default rule, default fit | 0.86 | 47,247 | 55,100 | 551 |
| HP, pairing 1, E ≤ 10 | default rule, default fit | 0.83 | 4,592 | 5,510 | 551 |
| HP, pairing 1, E ≤ 1 | default rule, default fit | 0.73 | 404 | 551 | 551 |
| HP, pairing 1, E ≤ 0.1 | default rule, default fit | 0.58 | 32 | 55.1 | 551 |
| HP, pairing 1 by query length, under 150 | default rule, default fit | 0.51 | 686 | 1,340 | 134 |
| HP, pairing 1 by query length, 150-299 | default rule, default fit | 0.86 | 1,675 | 1,940 | 194 |
| HP, pairing 1 by query length, 300-499 | default rule, default fit | 0.96 | 1,504 | 1,560 | 156 |
| HP, pairing 1 by query length, 500+ | default rule, default fit | 1.09 | 727 | 670 | 67 |
| gbmr4, pairing 1, E ≤ 100 | default rule, default fit | 1.00 | 27,620 | 27,600 | 276 |
| gbmr4, pairing 1, E ≤ 10 | default rule, default fit | 0.97 | 2,666 | 2,760 | 276 |
| gbmr4, pairing 1, E ≤ 1 | default rule, default fit | 0.86 | 237 | 276 | 276 |
| gbmr4, pairing 1, E ≤ 0.1 | default rule, default fit | 0.62 | 17 | 27.6 | 276 |
| protein20, pairing 1, E ≤ 100 | default rule, default fit | 0.31 | 138,664 | 440,300 | 4,403 |
| protein20, pairing 1, E ≤ 10 | default rule, default fit | 1.04 | 45,802 | 44,030 | 4,403 |
| protein20, pairing 1, E ≤ 1 | default rule, default fit | 0.39 | 1,705 | 4,403 | 4,403 |
| protein20, pairing 1, E ≤ 0.1 | default rule, default fit | 0.10 | 45 | 440.3 | 4,403 |
| protein20, pairing 3, E ≤ 1 | default rule, default fit | 0.03 | 137 | 4,403 | 4,403 |
| protein20, pairing 3, E ≤ 0.1 | default rule, default fit | 0.00 | 1 | 440.3 | 4,403 |
| protein20, pairing 1, by whole raw score, S ≥ 6 | default rule, default fit | 0.98 | 87,548 | 89,302.1 | 4,403 |
| protein20, pairing 1, by whole raw score, S ≥ 7 | default rule, default fit | 0.98 | 5,357 | 5,469.02 | 4,403 |
| protein20, pairing 1, by whole raw score, S ≥ 8 | default rule, default fit | 0.96 | 321 | 335.322 | 4,403 |

</details>

Every drawn value, printed or not, with its counts and its source row: `tables/drawn_values/S7a.csv`, `tables/drawn_values/S7b.csv`.

**Not measured**

- `gbmr4` was searched only in the first pairing.
- The other alphabets were searched only in the first pairing.
- `cys2`, "not measured (not run)": no search was started, because the first index gave no fit. The log's own words are in `tables/part_b_not_run.csv`.
- `sdm12`, `mmseqs12`, `wass14`, `hsdm17`, `uniprot18` and `massspec18`, "not measured (no fit)": the index log says the chance regions of the 200 calibration proteins were too few, or fell in too few score steps, to fit a line, so there is no default calibration to test. The log's own words are in `tables/part_b_not_run.csv`.
