# Supplementary figures on E-value calibration

At cutoff c, each query and target count once if their lowest region E-value is at most c.
The expected count is c times all queries searched, including queries with no hits.
A ratio of 1 means the two counts agree. Above 1, more pairs pass than expected.
For comparisons restricted to an annotation group, the tables give the expected count for that group.
An annotation can be missing even when two proteins are related.

HP groups amino acids into two classes and uses 15 residues per k-mer, a consecutive stretch of residues.
gbmr4 uses four classes and 10 residues. protein20 keeps all 20 amino acids and uses five residues.
The default fit estimates two constants from matches between 200 calibration proteins and the database.
The scale K multiplies the expected count. The slope r determines how fast the count falls as the score increases.
The closed form calculates the constants from a formula.


## S1. Shuffled yeast proteins produce fewer pairs than expected under the default fit.

**What the marks are**

Measured black circles show the default rule, squares the rule `pair`, and triangles the rule `region-scaled`. The rules estimate the chance of a residue match from the length-adjusted region, the whole pair or the region with the full overlap factor, respectively. Black plus signs allow one shared k-mer. Teal circles use a fit on shuffled sequences. Grey filled marks use the closed form with K = 0.93 and r = 1. Upright ticks show computed ratios after scoring the same search with different calibration proteins. Open grey circles show the computed ratio expected from whole score steps. Thin lines show a computed approximate 95% range from counting noise, (found ± 1.96 √found) / expected. The grey band covers 0.80 to 1.25. The grey line marks 1.00. A red dashed line marks 1.25. Red rings flag larger values. Top marks use E ≤ 10 and bottom marks E ≤ 1. Read paired numbers in black then grey order and draws in seed order. Arrows indicate values outside the axis. Black-edged grey circles show the automatic choice between a fitted line and the formula. Blue circles adjust the search area by score length. Brown circles apply the two-k-mer filter during fitting. Later measurements carry †. See the Part B table below for dates, settings and missing searches.

**What to see**

At E ≤ 10 the default ratios are 0.69 for HP, 0.72 for gbmr4 and 0.81 for protein20. HP reaches 0.98 with the rule `pair`. For protein20, one score point changes the expected count about 16-fold. At E ≤ 10 the closed form gives 0.23 against a computed reference of 0.34.

**Measured or computed, and from which table**

The 25 December 2026 searches used kmerseek 0.6.1 at `3eb942c`. In `found_over_expected_all_runs.csv`, each `stem` identifies one search. The tables below give `n_queries`, `pairs_found`, `pairs_expected` and `found_over_expected`. In `experiment-critic/found_over_expected_under_other_draws.csv`, `search` and `refit` identify each draw. The columns are `queries`, `found_pairs`, `expected_pairs` and `found_over_expected`. For the automatic choice, the fit spans at least four whole scores or the program uses the closed form when available. The computed reference uses `model_step_factor` in `comparisons/overview_by_setting_query_kind_rule_fit.csv`.

| Search or group | Cutoff | Queries | Found | Expected | Ratio |
|---|---:|---:|---:|---:|---:|
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 5236 | 7590 | 0.69 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 498 | 759 | 0.66 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 6094 | 7590 | 0.80 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 579 | 759 | 0.76 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 7437 | 7590 | 0.98 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 732 | 759 | 0.96 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 6374 | 7590 | 0.84 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 651 | 759 | 0.86 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 5438 | 7590 | 0.72 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 513 | 759 | 0.68 |
| auto.hp_lehninger2.base | 10 | 759 | 5215 | 7590 | 0.69 |
| auto.hp_lehninger2.base | 1 | 759 | 503 | 759 | 0.66 |
| area.hp_lehninger2.base | 10 | 759 | 5142 | 7590 | 0.68 |
| area.hp_lehninger2.base | 1 | 759 | 564 | 759 | 0.74 |
| filter.hp_lehninger2.base | 10 | 759 | 5318 | 7590 | 0.70 |
| filter.hp_lehninger2.base | 1 | 759 | 506 | 759 | 0.67 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed2 | 10 | 759 | 5285 | 7590 | 0.70 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed3 | 10 | 759 | 5364 | 7590 | 0.71 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed4 | 10 | 759 | 5080 | 7590 | 0.67 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed2 | 1 | 759 | 472 | 759 | 0.62 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed3 | 1 | 759 | 539 | 759 | 0.71 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed4 | 1 | 759 | 423 | 759 | 0.56 |
| base.gbmr4.yeast_shuffled.sub16.ecoli | 10 | 380 | 2722 | 3800 | 0.72 |
| base.gbmr4.yeast_shuffled.sub16.ecoli | 1 | 380 | 207 | 380 | 0.54 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli | 10 | 190 | 1632 | 1900 | 0.86 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli | 1 | 190 | 179 | 190 | 0.94 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli | 10 | 190 | 1508 | 1900 | 0.79 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli | 1 | 190 | 129 | 190 | 0.68 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli | 10 | 380 | 2730 | 3800 | 0.72 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli | 1 | 380 | 208 | 380 | 0.55 |
| auto.gbmr4.base | 10 | 759 | 5196 | 7590 | 0.68 |
| auto.gbmr4.base | 1 | 759 | 436 | 759 | 0.57 |
| area.gbmr4.base | 10 | 759 | 5120 | 7590 | 0.67 |
| area.gbmr4.base | 1 | 759 | 431 | 759 | 0.57 |
| filter.gbmr4.base | 10 | 759 | 5212 | 7590 | 0.69 |
| filter.gbmr4.base | 1 | 759 | 439 | 759 | 0.58 |
| base.protein20.yeast_shuffled.ecoli | 10 | 6067 | 49025 | 60670 | 0.81 |
| base.protein20.yeast_shuffled.ecoli | 1 | 6067 | 903 | 6067 | 0.15 |
| kak093.protein20.yeast_shuffled.ecoli | 10 | 6067 | 13835 | 60670 | 0.23 |
| kak093.protein20.yeast_shuffled.ecoli | 1 | 6067 | 1512 | 6067 | 0.25 |
| pairrule.protein20.yeast_shuffled.ecoli | 10 | 6067 | 45295 | 60670 | 0.75 |
| pairrule.protein20.yeast_shuffled.ecoli | 1 | 6067 | 1610 | 6067 | 0.27 |
| pairrule093.protein20.yeast_shuffled.ecoli | 10 | 6067 | 16494 | 60670 | 0.27 |
| pairrule093.protein20.yeast_shuffled.ecoli | 1 | 6067 | 2050 | 6067 | 0.34 |
| regionscaled093.protein20.yeast_shuffled.ecoli | 10 | 6067 | 15167 | 60670 | 0.25 |
| regionscaled093.protein20.yeast_shuffled.ecoli | 1 | 6067 | 1756 | 6067 | 0.29 |
| mink1.protein20.yeast_shuffled.ecoli | 10 | 6067 | 65822 | 60670 | 1.08 |
| mink1.protein20.yeast_shuffled.ecoli | 1 | 6067 | 908 | 6067 | 0.15 |
| auto.protein20.base | 10 | 759 | 1788 | 7590 | 0.24 |
| auto.protein20.base | 1 | 759 | 228 | 759 | 0.30 |
| area.protein20.base | 10 | 759 | 5805 | 7590 | 0.76 |
| area.protein20.base | 1 | 759 | 152 | 759 | 0.20 |
| filter.protein20.base | 10 | 759 | 5934 | 7590 | 0.78 |
| filter.protein20.base | 1 | 759 | 142 | 759 | 0.19 |
| base.protein20.yeast_shuffled.ecoli seed3 | 10 | 6067 | 79917 | 60670 | 1.32 |
| base.protein20.yeast_shuffled.ecoli seed4 | 10 | 6067 | 18360 | 60670 | 0.30 |
| base.protein20.yeast_shuffled.ecoli seed3 | 1 | 6067 | 5124 | 6067 | 0.84 |
| base.protein20.yeast_shuffled.ecoli seed4 | 1 | 6067 | 68 | 6067 | 0.01 |
| default.dayhoff6.base | 10 | 759 | 4955 | 7590 | 0.65 |
| default.dayhoff6.base | 1 | 759 | 445 | 759 | 0.59 |
| default.hp_thomas_dill2.base | 10 | 759 | 5387 | 7590 | 0.71 |
| default.hp_thomas_dill2.base | 1 | 759 | 453 | 759 | 0.60 |
| default.hp_kyte_doolittle2.base | 10 | 759 | 6497 | 7590 | 0.86 |
| default.hp_kyte_doolittle2.base | 1 | 759 | 589 | 759 | 0.78 |
| default.hp_thomas_dill_no_c2.base | 10 | 759 | 5564 | 7590 | 0.73 |
| default.hp_thomas_dill_no_c2.base | 1 | 759 | 496 | 759 | 0.65 |
| default.hp_lehninger_c_nonpolar2.base | 10 | 759 | 4438 | 7590 | 0.58 |
| default.hp_lehninger_c_nonpolar2.base | 1 | 759 | 399 | 759 | 0.53 |
| default.hp_lehninger_hpc3.base | 10 | 759 | 4869 | 7590 | 0.64 |
| default.hp_lehninger_hpc3.base | 1 | 759 | 441 | 759 | 0.58 |
| default.hp_pbotc_1st_ed2.base | 10 | 759 | 6553 | 7590 | 0.86 |
| default.hp_pbotc_1st_ed2.base | 1 | 759 | 709 | 759 | 0.93 |
| default.hp_pbotc_1st_ed_hpc3.base | 10 | 759 | 5735 | 7590 | 0.76 |
| default.hp_pbotc_1st_ed_hpc3.base | 1 | 759 | 471 | 759 | 0.62 |
| default.polarity4.base | 10 | 759 | 0 | 7590 | 0.00 |
| default.polarity4.base | 1 | 759 | 0 | 759 | 0.00 |
| default.aro_hyd_chg_pol4.base | 10 | 759 | 5580 | 7590 | 0.74 |
| default.aro_hyd_chg_pol4.base | 1 | 759 | 428 | 759 | 0.56 |
| default.aro_hyd_arg_chg_pol5.base | 10 | 759 | 5719 | 7590 | 0.75 |
| default.aro_hyd_arg_chg_pol5.base | 1 | 759 | 473 | 759 | 0.62 |
| default.wwmj5.base | 10 | 759 | 5086 | 7590 | 0.67 |
| default.wwmj5.base | 1 | 759 | 486 | 759 | 0.64 |
| default.gbmr7.base | 10 | 759 | 0 | 7590 | 0.00 |
| default.gbmr7.base | 1 | 759 | 0 | 759 | 0.00 |
| default.funcgroups8.base | 10 | 759 | 853 | 7590 | 0.11 |
| default.funcgroups8.base | 1 | 759 | 13 | 759 | 0.02 |

**Not measured**

Values smaller than 0.005 round to 0.00. Parentheses show the counts for fewer than ten pairs. Only HP has a fit on shuffled sequences here. Only protein20 has the fixed closed form. The gbmr4 table has no other draw for this search. Protein20 has no second seed for this search. See Part B for the additional alphabets and flags.

## S2. The ratio changes with the E-value cutoff.

**What the marks are**

Measured black circles show the default rule, squares the rule `pair`, and triangles the rule `region-scaled`. The rules estimate the chance of a residue match from the length-adjusted region, the whole pair or the region with the full overlap factor, respectively. Black plus signs allow one shared k-mer. Teal circles use a fit on shuffled sequences. Grey filled marks use the closed form with K = 0.93 and r = 1. Upright ticks show computed ratios after scoring the same search with different calibration proteins. Open grey circles show the computed ratio expected from whole score steps. The dashed grey line joins the computed expectations. Thin connecting lines join measurements from the same search. Small horizontal offsets separate searches at each cutoff. Thin lines show a computed approximate 95% range from counting noise, (found ± 1.96 √found) / expected. The grey band covers 0.80 to 1.25. The grey line marks 1.00. A red dashed line marks 1.25. Red rings flag larger values. Arrows give values outside the axis. Parentheses give counts below ten. Black-edged grey circles show the automatic choice between a fitted line and the formula. Blue circles adjust the search area by score length. Brown circles apply the two-k-mer filter during fitting. Later measurements carry †. See the Part B table below for dates, settings and missing searches.

**What to see**

From E ≤ 100 to E ≤ 0.1, the default HP ratio falls from 0.74 to 0.57. At E ≤ 0.1 the gbmr4 rule `pair` gives 1.26 from 24 pairs. Its search used every 32nd query and the default used every 16th.

**Measured or computed, and from which table**

The 25 December 2026 searches used kmerseek 0.6.1 at `3eb942c`. In `found_over_expected_all_runs.csv`, each `stem` identifies one search. The tables below give `n_queries`, `pairs_found`, `pairs_expected` and `found_over_expected`. In `experiment-critic/found_over_expected_under_other_draws.csv`, `search` and `refit` identify each draw. The columns are `queries`, `found_pairs`, `expected_pairs` and `found_over_expected`. For the automatic choice, the fit spans at least four whole scores or the program uses the closed form when available. The computed reference uses `model_step_factor` in `comparisons/overview_by_setting_query_kind_rule_fit.csv`.

| Search or group | Cutoff | Queries | Found | Expected | Ratio |
|---|---:|---:|---:|---:|---:|
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli | 100 | 759 | 55955 | 75900 | 0.74 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 5236 | 7590 | 0.69 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 498 | 759 | 0.66 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli | 0.1 | 759 | 43 | 75.9 | 0.57 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli | 100 | 759 | 63566 | 75900 | 0.84 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 6094 | 7590 | 0.80 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 579 | 759 | 0.76 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli | 0.1 | 759 | 49 | 75.9 | 0.65 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli | 100 | 759 | 70002 | 75900 | 0.92 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 7437 | 7590 | 0.98 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 732 | 759 | 0.96 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli | 0.1 | 759 | 73 | 75.9 | 0.96 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli | 100 | 759 | 61689 | 75900 | 0.81 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 6374 | 7590 | 0.84 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 651 | 759 | 0.86 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli | 0.1 | 759 | 58 | 75.9 | 0.76 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli | 100 | 759 | 58331 | 75900 | 0.77 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli | 10 | 759 | 5438 | 7590 | 0.72 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli | 1 | 759 | 513 | 759 | 0.68 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli | 0.1 | 759 | 44 | 75.9 | 0.58 |
| auto.hp_lehninger2.base | 100 | 759 | 54398 | 75900 | 0.72 |
| auto.hp_lehninger2.base | 10 | 759 | 5215 | 7590 | 0.69 |
| auto.hp_lehninger2.base | 1 | 759 | 503 | 759 | 0.66 |
| auto.hp_lehninger2.base | 0.1 | 759 | 46 | 75.9 | 0.61 |
| area.hp_lehninger2.base | 100 | 759 | 52450 | 75900 | 0.69 |
| area.hp_lehninger2.base | 10 | 759 | 5142 | 7590 | 0.68 |
| area.hp_lehninger2.base | 1 | 759 | 564 | 759 | 0.74 |
| area.hp_lehninger2.base | 0.1 | 759 | 94 | 75.9 | 1.24 |
| filter.hp_lehninger2.base | 100 | 759 | 56048 | 75900 | 0.74 |
| filter.hp_lehninger2.base | 10 | 759 | 5318 | 7590 | 0.70 |
| filter.hp_lehninger2.base | 1 | 759 | 506 | 759 | 0.67 |
| filter.hp_lehninger2.base | 0.1 | 759 | 46 | 75.9 | 0.61 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed2 | 10 | 759 | 5285 | 7590 | 0.70 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed3 | 10 | 759 | 5364 | 7590 | 0.71 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed4 | 10 | 759 | 5080 | 7590 | 0.67 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed2 | 1 | 759 | 472 | 759 | 0.62 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed3 | 1 | 759 | 539 | 759 | 0.71 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed4 | 1 | 759 | 423 | 759 | 0.56 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed2 | 0.1 | 759 | 39 | 75.9 | 0.51 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed3 | 0.1 | 759 | 46 | 75.9 | 0.61 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli seed4 | 0.1 | 759 | 32 | 75.9 | 0.42 |
| base.gbmr4.yeast_shuffled.sub16.ecoli | 100 | 380 | 34645 | 38000 | 0.91 |
| base.gbmr4.yeast_shuffled.sub16.ecoli | 10 | 380 | 2722 | 3800 | 0.72 |
| base.gbmr4.yeast_shuffled.sub16.ecoli | 1 | 380 | 207 | 380 | 0.54 |
| base.gbmr4.yeast_shuffled.sub16.ecoli | 0.1 | 380 | 25 | 38 | 0.66 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli | 100 | 190 | 15540 | 19000 | 0.82 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli | 10 | 190 | 1632 | 1900 | 0.86 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli | 1 | 190 | 179 | 190 | 0.94 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli | 0.1 | 190 | 24 | 19 | 1.26 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli | 100 | 190 | 17817 | 19000 | 0.94 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli | 10 | 190 | 1508 | 1900 | 0.79 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli | 1 | 190 | 129 | 190 | 0.68 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli | 0.1 | 190 | 16 | 19 | 0.84 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli | 100 | 380 | 34799 | 38000 | 0.92 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli | 10 | 380 | 2730 | 3800 | 0.72 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli | 1 | 380 | 208 | 380 | 0.55 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli | 0.1 | 380 | 25 | 38 | 0.66 |
| auto.gbmr4.base | 100 | 759 | 68034 | 75900 | 0.90 |
| auto.gbmr4.base | 10 | 759 | 5196 | 7590 | 0.68 |
| auto.gbmr4.base | 1 | 759 | 436 | 759 | 0.57 |
| auto.gbmr4.base | 0.1 | 759 | 42 | 75.9 | 0.55 |
| area.gbmr4.base | 100 | 759 | 68246 | 75900 | 0.90 |
| area.gbmr4.base | 10 | 759 | 5120 | 7590 | 0.67 |
| area.gbmr4.base | 1 | 759 | 431 | 759 | 0.57 |
| area.gbmr4.base | 0.1 | 759 | 40 | 75.9 | 0.53 |
| filter.gbmr4.base | 100 | 759 | 68276 | 75900 | 0.90 |
| filter.gbmr4.base | 10 | 759 | 5212 | 7590 | 0.69 |
| filter.gbmr4.base | 1 | 759 | 439 | 759 | 0.58 |
| filter.gbmr4.base | 0.1 | 759 | 42 | 75.9 | 0.55 |
| base.protein20.yeast_shuffled.ecoli | 100 | 6067 | 256238 | 606700 | 0.42 |
| base.protein20.yeast_shuffled.ecoli | 10 | 6067 | 49025 | 60670 | 0.81 |
| base.protein20.yeast_shuffled.ecoli | 1 | 6067 | 903 | 6067 | 0.15 |
| base.protein20.yeast_shuffled.ecoli | 0.1 | 6067 | 12 | 606.7 | 0.02 |
| kak093.protein20.yeast_shuffled.ecoli | 100 | 6067 | 135339 | 606700 | 0.22 |
| kak093.protein20.yeast_shuffled.ecoli | 10 | 6067 | 13835 | 60670 | 0.23 |
| kak093.protein20.yeast_shuffled.ecoli | 1 | 6067 | 1512 | 6067 | 0.25 |
| kak093.protein20.yeast_shuffled.ecoli | 0.1 | 6067 | 174 | 606.7 | 0.29 |
| pairrule.protein20.yeast_shuffled.ecoli | 100 | 6067 | 202812 | 606700 | 0.33 |
| pairrule.protein20.yeast_shuffled.ecoli | 10 | 6067 | 45295 | 60670 | 0.75 |
| pairrule.protein20.yeast_shuffled.ecoli | 1 | 6067 | 1610 | 6067 | 0.27 |
| pairrule.protein20.yeast_shuffled.ecoli | 0.1 | 6067 | 51 | 606.7 | 0.08 |
| pairrule093.protein20.yeast_shuffled.ecoli | 100 | 6067 | 140068 | 606700 | 0.23 |
| pairrule093.protein20.yeast_shuffled.ecoli | 10 | 6067 | 16494 | 60670 | 0.27 |
| pairrule093.protein20.yeast_shuffled.ecoli | 1 | 6067 | 2050 | 6067 | 0.34 |
| pairrule093.protein20.yeast_shuffled.ecoli | 0.1 | 6067 | 236 | 606.7 | 0.39 |
| regionscaled093.protein20.yeast_shuffled.ecoli | 100 | 6067 | 137383 | 606700 | 0.23 |
| regionscaled093.protein20.yeast_shuffled.ecoli | 10 | 6067 | 15167 | 60670 | 0.25 |
| regionscaled093.protein20.yeast_shuffled.ecoli | 1 | 6067 | 1756 | 6067 | 0.29 |
| regionscaled093.protein20.yeast_shuffled.ecoli | 0.1 | 6067 | 208 | 606.7 | 0.34 |
| mink1.protein20.yeast_shuffled.ecoli | 100 | 6067 | 1738125 | 606700 | 2.86 |
| mink1.protein20.yeast_shuffled.ecoli | 10 | 6067 | 65822 | 60670 | 1.08 |
| mink1.protein20.yeast_shuffled.ecoli | 1 | 6067 | 908 | 6067 | 0.15 |
| mink1.protein20.yeast_shuffled.ecoli | 0.1 | 6067 | 12 | 606.7 | 0.02 |
| auto.protein20.base | 100 | 759 | 16900 | 75900 | 0.22 |
| auto.protein20.base | 10 | 759 | 1788 | 7590 | 0.24 |
| auto.protein20.base | 1 | 759 | 228 | 759 | 0.30 |
| auto.protein20.base | 0.1 | 759 | 15 | 75.9 | 0.20 |
| area.protein20.base | 100 | 759 | 32312 | 75900 | 0.43 |
| area.protein20.base | 10 | 759 | 5805 | 7590 | 0.76 |
| area.protein20.base | 1 | 759 | 152 | 759 | 0.20 |
| area.protein20.base | 0.1 | 759 | 2 | 75.9 | 0.03 |
| filter.protein20.base | 100 | 759 | 32614 | 75900 | 0.43 |
| filter.protein20.base | 10 | 759 | 5934 | 7590 | 0.78 |
| filter.protein20.base | 1 | 759 | 142 | 759 | 0.19 |
| filter.protein20.base | 0.1 | 759 | 2 | 75.9 | 0.03 |
| base.protein20.yeast_shuffled.ecoli seed3 | 10 | 6067 | 79917 | 60670 | 1.32 |
| base.protein20.yeast_shuffled.ecoli seed4 | 10 | 6067 | 18360 | 60670 | 0.30 |
| base.protein20.yeast_shuffled.ecoli seed3 | 1 | 6067 | 5124 | 6067 | 0.84 |
| base.protein20.yeast_shuffled.ecoli seed4 | 1 | 6067 | 68 | 6067 | 0.01 |
| base.protein20.yeast_shuffled.ecoli seed3 | 0.1 | 6067 | 294 | 606.7 | 0.48 |
| base.protein20.yeast_shuffled.ecoli seed4 | 0.1 | 6067 | 0 | 606.7 | 0.00 |
| default.dayhoff6.base | 100 | 759 | 27035 | 75900 | 0.36 |
| default.dayhoff6.base | 10 | 759 | 4955 | 7590 | 0.65 |
| default.dayhoff6.base | 1 | 759 | 445 | 759 | 0.59 |
| default.dayhoff6.base | 0.1 | 759 | 36 | 75.9 | 0.47 |
| default.hp_thomas_dill2.base | 100 | 759 | 60053 | 75900 | 0.79 |
| default.hp_thomas_dill2.base | 10 | 759 | 5387 | 7590 | 0.71 |
| default.hp_thomas_dill2.base | 1 | 759 | 453 | 759 | 0.60 |
| default.hp_thomas_dill2.base | 0.1 | 759 | 33 | 75.9 | 0.43 |
| default.hp_kyte_doolittle2.base | 100 | 759 | 66170 | 75900 | 0.87 |
| default.hp_kyte_doolittle2.base | 10 | 759 | 6497 | 7590 | 0.86 |
| default.hp_kyte_doolittle2.base | 1 | 759 | 589 | 759 | 0.78 |
| default.hp_kyte_doolittle2.base | 0.1 | 759 | 48 | 75.9 | 0.63 |
| default.hp_thomas_dill_no_c2.base | 100 | 759 | 59648 | 75900 | 0.79 |
| default.hp_thomas_dill_no_c2.base | 10 | 759 | 5564 | 7590 | 0.73 |
| default.hp_thomas_dill_no_c2.base | 1 | 759 | 496 | 759 | 0.65 |
| default.hp_thomas_dill_no_c2.base | 0.1 | 759 | 42 | 75.9 | 0.55 |
| default.hp_lehninger_c_nonpolar2.base | 100 | 759 | 51908 | 75900 | 0.68 |
| default.hp_lehninger_c_nonpolar2.base | 10 | 759 | 4438 | 7590 | 0.58 |
| default.hp_lehninger_c_nonpolar2.base | 1 | 759 | 399 | 759 | 0.53 |
| default.hp_lehninger_c_nonpolar2.base | 0.1 | 759 | 34 | 75.9 | 0.45 |
| default.hp_lehninger_hpc3.base | 100 | 759 | 66376 | 75900 | 0.87 |
| default.hp_lehninger_hpc3.base | 10 | 759 | 4869 | 7590 | 0.64 |
| default.hp_lehninger_hpc3.base | 1 | 759 | 441 | 759 | 0.58 |
| default.hp_lehninger_hpc3.base | 0.1 | 759 | 35 | 75.9 | 0.46 |
| default.hp_pbotc_1st_ed2.base | 100 | 759 | 57752 | 75900 | 0.76 |
| default.hp_pbotc_1st_ed2.base | 10 | 759 | 6553 | 7590 | 0.86 |
| default.hp_pbotc_1st_ed2.base | 1 | 759 | 709 | 759 | 0.93 |
| default.hp_pbotc_1st_ed2.base | 0.1 | 759 | 73 | 75.9 | 0.96 |
| default.hp_pbotc_1st_ed_hpc3.base | 100 | 759 | 85887 | 75900 | 1.13 |
| default.hp_pbotc_1st_ed_hpc3.base | 10 | 759 | 5735 | 7590 | 0.76 |
| default.hp_pbotc_1st_ed_hpc3.base | 1 | 759 | 471 | 759 | 0.62 |
| default.hp_pbotc_1st_ed_hpc3.base | 0.1 | 759 | 37 | 75.9 | 0.49 |
| default.polarity4.base | 100 | 759 | 9 | 75900 | 0.00 |
| default.polarity4.base | 10 | 759 | 0 | 7590 | 0.00 |
| default.polarity4.base | 1 | 759 | 0 | 759 | 0.00 |
| default.polarity4.base | 0.1 | 759 | 0 | 75.9 | 0.00 |
| default.aro_hyd_chg_pol4.base | 100 | 759 | 63002 | 75900 | 0.83 |
| default.aro_hyd_chg_pol4.base | 10 | 759 | 5580 | 7590 | 0.74 |
| default.aro_hyd_chg_pol4.base | 1 | 759 | 428 | 759 | 0.56 |
| default.aro_hyd_chg_pol4.base | 0.1 | 759 | 21 | 75.9 | 0.28 |
| default.aro_hyd_arg_chg_pol5.base | 100 | 759 | 59331 | 75900 | 0.78 |
| default.aro_hyd_arg_chg_pol5.base | 10 | 759 | 5719 | 7590 | 0.75 |
| default.aro_hyd_arg_chg_pol5.base | 1 | 759 | 473 | 759 | 0.62 |
| default.aro_hyd_arg_chg_pol5.base | 0.1 | 759 | 30 | 75.9 | 0.40 |
| default.wwmj5.base | 100 | 759 | 33461 | 75900 | 0.44 |
| default.wwmj5.base | 10 | 759 | 5086 | 7590 | 0.67 |
| default.wwmj5.base | 1 | 759 | 486 | 759 | 0.64 |
| default.wwmj5.base | 0.1 | 759 | 30 | 75.9 | 0.40 |
| default.gbmr7.base | 100 | 759 | 0 | 75900 | 0.00 |
| default.gbmr7.base | 10 | 759 | 0 | 7590 | 0.00 |
| default.gbmr7.base | 1 | 759 | 0 | 759 | 0.00 |
| default.gbmr7.base | 0.1 | 759 | 0 | 75.9 | 0.00 |
| default.funcgroups8.base | 100 | 759 | 8084 | 75900 | 0.11 |
| default.funcgroups8.base | 10 | 759 | 853 | 7590 | 0.11 |
| default.funcgroups8.base | 1 | 759 | 13 | 759 | 0.02 |
| default.funcgroups8.base | 0.1 | 759 | 0 | 75.9 | 0.00 |

**Not measured**

Values smaller than 0.005 round to 0.00. Parentheses show the counts for fewer than ten pairs. Only HP has a fit on shuffled sequences here. Only protein20 has the fixed closed form. The gbmr4 table has no other draw for this search. Protein20 has no second seed for this search. See Part B for the additional alphabets and flags.

## S3. Short HP queries produce fewer matches per expected pair.

**What the marks are**

Measured black circles show the default rule, squares the rule `pair`, and triangles the rule `region-scaled`. The rules estimate the chance of a residue match from the length-adjusted region, the whole pair or the region with the full overlap factor, respectively. Black plus signs allow one shared k-mer. Teal circles use a fit on shuffled sequences. Grey filled marks use the closed form with K = 0.93 and r = 1. Thin lines join the same search across lengths in a–c. Marks have small horizontal offsets within a length group. Thin lines show a computed approximate 95% range from counting noise, (found ± 1.96 √found) / expected. The grey band covers 0.80 to 1.25. The grey line marks 1.00. A red dashed line marks 1.25. Red rings flag larger values. In d, black circles on the left and right show E ≤ 10 and E ≤ 1. Daggers mark later measurements.

**What to see**

At E ≤ 10 the HP default rises from 0.43 below 150 residues to 0.76 at 500 residues or more. Panel d uses a separate set of shuffled E. coli proteins. Cutting the long proteins into 100-residue pieces changes the ratio from 1.09 to 0.58.

**Measured or computed, and from which table**

The 25 December 2026 searches used kmerseek 0.6.1 at `3eb942c`. In `found_over_expected_all_runs.csv`, each `stem` identifies one search. The tables below give `n_queries`, `pairs_found`, `pairs_expected` and `found_over_expected`. Panel d uses `experiment-critic/cut_pieces_against_whole_proteins.csv`, columns `queries_are`, `queries`, `found_pairs`, `expected_pairs`, `found_over_expected`, `poisson95_low` and `poisson95_high`. Pieces from the same parent share its composition.

| Search or group | Cutoff | Queries | Found | Expected | Ratio |
|---|---:|---:|---:|---:|---:|
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli under 150 | 10 | 105 | 448 | 1050 | 0.43 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli 150-299 | 10 | 170 | 1119 | 1700 | 0.66 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli 300-499 | 10 | 193 | 1459 | 1930 | 0.76 |
| base.hp_lehninger2.yeast_shuffled.sub8.ecoli 500+ | 10 | 291 | 2210 | 2910 | 0.76 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli under 150 | 10 | 105 | 515 | 1050 | 0.49 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli 150-299 | 10 | 170 | 1265 | 1700 | 0.74 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli 300-499 | 10 | 193 | 1703 | 1930 | 0.88 |
| shuffledfit.hp_lehninger2.yeast_shuffled.sub8.ecoli 500+ | 10 | 291 | 2611 | 2910 | 0.90 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli under 150 | 10 | 105 | 529 | 1050 | 0.50 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli 150-299 | 10 | 170 | 1431 | 1700 | 0.84 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli 300-499 | 10 | 193 | 1903 | 1930 | 0.99 |
| pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli 500+ | 10 | 291 | 3574 | 2910 | 1.23 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli under 150 | 10 | 105 | 491 | 1050 | 0.47 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli 150-299 | 10 | 170 | 1269 | 1700 | 0.75 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli 300-499 | 10 | 193 | 1706 | 1930 | 0.88 |
| regionscaled.hp_lehninger2.yeast_shuffled.sub8.ecoli 500+ | 10 | 291 | 2908 | 2910 | 1.00 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli under 150 | 10 | 105 | 501 | 1050 | 0.48 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli 150-299 | 10 | 170 | 1189 | 1700 | 0.70 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli 300-499 | 10 | 193 | 1508 | 1930 | 0.78 |
| mink1.hp_lehninger2.yeast_shuffled.sub8.ecoli 500+ | 10 | 291 | 2240 | 2910 | 0.77 |
| base.gbmr4.yeast_shuffled.sub16.ecoli under 150 | 10 | 49 | 303 | 490 | 0.62 |
| base.gbmr4.yeast_shuffled.sub16.ecoli 150-299 | 10 | 82 | 633 | 820 | 0.77 |
| base.gbmr4.yeast_shuffled.sub16.ecoli 300-499 | 10 | 104 | 783 | 1040 | 0.75 |
| base.gbmr4.yeast_shuffled.sub16.ecoli 500+ | 10 | 145 | 1003 | 1450 | 0.69 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli under 150 | 10 | 22 | 103 | 220 | 0.47 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli 150-299 | 10 | 48 | 378 | 480 | 0.79 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli 300-499 | 10 | 48 | 394 | 480 | 0.82 |
| pairrule.gbmr4.yeast_shuffled.sub32.ecoli 500+ | 10 | 72 | 757 | 720 | 1.05 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli under 150 | 10 | 22 | 176 | 220 | 0.80 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli 150-299 | 10 | 48 | 396 | 480 | 0.82 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli 300-499 | 10 | 48 | 397 | 480 | 0.83 |
| regionscaled.gbmr4.yeast_shuffled.sub32.ecoli 500+ | 10 | 72 | 539 | 720 | 0.75 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli under 150 | 10 | 49 | 310 | 490 | 0.63 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli 150-299 | 10 | 82 | 634 | 820 | 0.77 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli 300-499 | 10 | 104 | 783 | 1040 | 0.75 |
| mink1.gbmr4.yeast_shuffled.sub16.ecoli 500+ | 10 | 145 | 1003 | 1450 | 0.69 |
| base.protein20.yeast_shuffled.ecoli under 150 | 10 | 876 | 4841 | 8760 | 0.55 |
| base.protein20.yeast_shuffled.ecoli 150-299 | 10 | 1309 | 15476 | 13090 | 1.18 |
| base.protein20.yeast_shuffled.ecoli 300-499 | 10 | 1645 | 21663 | 16450 | 1.32 |
| base.protein20.yeast_shuffled.ecoli 500+ | 10 | 2237 | 7045 | 22370 | 0.31 |
| kak093.protein20.yeast_shuffled.ecoli under 150 | 10 | 876 | 3026 | 8760 | 0.35 |
| kak093.protein20.yeast_shuffled.ecoli 150-299 | 10 | 1309 | 3262 | 13090 | 0.25 |
| kak093.protein20.yeast_shuffled.ecoli 300-499 | 10 | 1645 | 2066 | 16450 | 0.13 |
| kak093.protein20.yeast_shuffled.ecoli 500+ | 10 | 2237 | 5481 | 22370 | 0.24 |
| pairrule.protein20.yeast_shuffled.ecoli under 150 | 10 | 876 | 4703 | 8760 | 0.54 |
| pairrule.protein20.yeast_shuffled.ecoli 150-299 | 10 | 1309 | 15146 | 13090 | 1.16 |
| pairrule.protein20.yeast_shuffled.ecoli 300-499 | 10 | 1645 | 18440 | 16450 | 1.12 |
| pairrule.protein20.yeast_shuffled.ecoli 500+ | 10 | 2237 | 7006 | 22370 | 0.31 |
| pairrule093.protein20.yeast_shuffled.ecoli under 150 | 10 | 876 | 3632 | 8760 | 0.41 |
| pairrule093.protein20.yeast_shuffled.ecoli 150-299 | 10 | 1309 | 4841 | 13090 | 0.37 |
| pairrule093.protein20.yeast_shuffled.ecoli 300-499 | 10 | 1645 | 2390 | 16450 | 0.15 |
| pairrule093.protein20.yeast_shuffled.ecoli 500+ | 10 | 2237 | 5631 | 22370 | 0.25 |
| regionscaled093.protein20.yeast_shuffled.ecoli under 150 | 10 | 876 | 3343 | 8760 | 0.38 |
| regionscaled093.protein20.yeast_shuffled.ecoli 150-299 | 10 | 1309 | 4018 | 13090 | 0.31 |
| regionscaled093.protein20.yeast_shuffled.ecoli 300-499 | 10 | 1645 | 2258 | 16450 | 0.14 |
| regionscaled093.protein20.yeast_shuffled.ecoli 500+ | 10 | 2237 | 5548 | 22370 | 0.25 |
| mink1.protein20.yeast_shuffled.ecoli under 150 | 10 | 876 | 21289 | 8760 | 2.43 |
| mink1.protein20.yeast_shuffled.ecoli 150-299 | 10 | 1309 | 15663 | 13090 | 1.20 |
| mink1.protein20.yeast_shuffled.ecoli 300-499 | 10 | 1645 | 21788 | 16450 | 1.32 |
| mink1.protein20.yeast_shuffled.ecoli 500+ | 10 | 2237 | 7082 | 22370 | 0.32 |
| default.dayhoff6.base under 150 | 10 | 119 | 497 | 1190 | 0.42 |
| default.dayhoff6.base 150-299 | 10 | 152 | 998 | 1520 | 0.66 |
| default.dayhoff6.base 300-499 | 10 | 195 | 1393 | 1950 | 0.71 |
| default.dayhoff6.base 500+ | 10 | 293 | 2067 | 2930 | 0.71 |
| default.hp_thomas_dill2.base under 150 | 10 | 119 | 522 | 1190 | 0.44 |
| default.hp_thomas_dill2.base 150-299 | 10 | 152 | 1015 | 1520 | 0.67 |
| default.hp_thomas_dill2.base 300-499 | 10 | 195 | 1567 | 1950 | 0.80 |
| default.hp_thomas_dill2.base 500+ | 10 | 293 | 2283 | 2930 | 0.78 |
| default.hp_kyte_doolittle2.base under 150 | 10 | 119 | 587 | 1190 | 0.49 |
| default.hp_kyte_doolittle2.base 150-299 | 10 | 152 | 1232 | 1520 | 0.81 |
| default.hp_kyte_doolittle2.base 300-499 | 10 | 195 | 1763 | 1950 | 0.90 |
| default.hp_kyte_doolittle2.base 500+ | 10 | 293 | 2915 | 2930 | 0.99 |
| default.hp_thomas_dill_no_c2.base under 150 | 10 | 119 | 521 | 1190 | 0.44 |
| default.hp_thomas_dill_no_c2.base 150-299 | 10 | 152 | 1049 | 1520 | 0.69 |
| default.hp_thomas_dill_no_c2.base 300-499 | 10 | 195 | 1592 | 1950 | 0.82 |
| default.hp_thomas_dill_no_c2.base 500+ | 10 | 293 | 2402 | 2930 | 0.82 |
| default.hp_lehninger_c_nonpolar2.base under 150 | 10 | 119 | 468 | 1190 | 0.39 |
| default.hp_lehninger_c_nonpolar2.base 150-299 | 10 | 152 | 821 | 1520 | 0.54 |
| default.hp_lehninger_c_nonpolar2.base 300-499 | 10 | 195 | 1293 | 1950 | 0.66 |
| default.hp_lehninger_c_nonpolar2.base 500+ | 10 | 293 | 1856 | 2930 | 0.63 |
| default.hp_lehninger_hpc3.base under 150 | 10 | 119 | 585 | 1190 | 0.49 |
| default.hp_lehninger_hpc3.base 150-299 | 10 | 152 | 937 | 1520 | 0.62 |
| default.hp_lehninger_hpc3.base 300-499 | 10 | 195 | 1408 | 1950 | 0.72 |
| default.hp_lehninger_hpc3.base 500+ | 10 | 293 | 1939 | 2930 | 0.66 |
| default.hp_pbotc_1st_ed2.base under 150 | 10 | 119 | 576 | 1190 | 0.48 |
| default.hp_pbotc_1st_ed2.base 150-299 | 10 | 152 | 1161 | 1520 | 0.76 |
| default.hp_pbotc_1st_ed2.base 300-499 | 10 | 195 | 1891 | 1950 | 0.97 |
| default.hp_pbotc_1st_ed2.base 500+ | 10 | 293 | 2925 | 2930 | 1.00 |
| default.hp_pbotc_1st_ed_hpc3.base under 150 | 10 | 119 | 729 | 1190 | 0.61 |
| default.hp_pbotc_1st_ed_hpc3.base 150-299 | 10 | 152 | 1112 | 1520 | 0.73 |
| default.hp_pbotc_1st_ed_hpc3.base 300-499 | 10 | 195 | 1589 | 1950 | 0.81 |
| default.hp_pbotc_1st_ed_hpc3.base 500+ | 10 | 293 | 2305 | 2930 | 0.79 |
| default.polarity4.base under 150 | 10 | 119 | 0 | 1190 | 0.00 |
| default.polarity4.base 150-299 | 10 | 152 | 0 | 1520 | 0.00 |
| default.polarity4.base 300-499 | 10 | 195 | 0 | 1950 | 0.00 |
| default.polarity4.base 500+ | 10 | 293 | 0 | 2930 | 0.00 |
| default.aro_hyd_chg_pol4.base under 150 | 10 | 119 | 763 | 1190 | 0.64 |
| default.aro_hyd_chg_pol4.base 150-299 | 10 | 152 | 1139 | 1520 | 0.75 |
| default.aro_hyd_chg_pol4.base 300-499 | 10 | 195 | 1495 | 1950 | 0.77 |
| default.aro_hyd_chg_pol4.base 500+ | 10 | 293 | 2183 | 2930 | 0.75 |
| default.aro_hyd_arg_chg_pol5.base under 150 | 10 | 119 | 765 | 1190 | 0.64 |
| default.aro_hyd_arg_chg_pol5.base 150-299 | 10 | 152 | 1172 | 1520 | 0.77 |
| default.aro_hyd_arg_chg_pol5.base 300-499 | 10 | 195 | 1521 | 1950 | 0.78 |
| default.aro_hyd_arg_chg_pol5.base 500+ | 10 | 293 | 2261 | 2930 | 0.77 |
| default.wwmj5.base under 150 | 10 | 119 | 570 | 1190 | 0.48 |
| default.wwmj5.base 150-299 | 10 | 152 | 1067 | 1520 | 0.70 |
| default.wwmj5.base 300-499 | 10 | 195 | 1429 | 1950 | 0.73 |
| default.wwmj5.base 500+ | 10 | 293 | 2020 | 2930 | 0.69 |
| default.gbmr7.base under 150 | 10 | 119 | 0 | 1190 | 0.00 |
| default.gbmr7.base 150-299 | 10 | 152 | 0 | 1520 | 0.00 |
| default.gbmr7.base 300-499 | 10 | 195 | 0 | 1950 | 0.00 |
| default.gbmr7.base 500+ | 10 | 293 | 0 | 2930 | 0.00 |
| default.funcgroups8.base under 150 | 10 | 119 | 121 | 1190 | 0.10 |
| default.funcgroups8.base 150-299 | 10 | 152 | 219 | 1520 | 0.14 |
| default.funcgroups8.base 300-499 | 10 | 195 | 273 | 1950 | 0.14 |
| default.funcgroups8.base 500+ | 10 | 293 | 240 | 2930 | 0.08 |
| whole shuffled proteins of 85 to 115 residues (the pieces' length) | 10 | 45 | 225 | 450 | 0.50 |
| whole shuffled proteins of 85 to 115 residues (the pieces' length) | 1 | 45 | 16 | 45 | 0.36 |
| whole shuffled proteins under 150 residues | 10 | 134 | 564 | 1340 | 0.42 |
| whole shuffled proteins under 150 residues | 1 | 134 | 45 | 134 | 0.34 |
| whole shuffled proteins of 150 to 299 residues | 10 | 194 | 1638 | 1940 | 0.84 |
| whole shuffled proteins of 150 to 299 residues | 1 | 194 | 141 | 194 | 0.73 |
| whole shuffled proteins of 300 to 499 residues | 10 | 156 | 1405 | 1560 | 0.90 |
| whole shuffled proteins of 300 to 499 residues | 1 | 156 | 135 | 156 | 0.87 |
| whole shuffled proteins of 500 or more residues (uncut) | 10 | 67 | 727 | 670 | 1.09 |
| whole shuffled proteins of 500 or more residues (uncut) | 1 | 67 | 69 | 67 | 1.03 |
| 100-residue pieces of the shuffled proteins of 500 or more residues | 10 | 448 | 2591 | 4480 | 0.58 |
| 100-residue pieces of the shuffled proteins of 500 or more residues | 1 | 448 | 232 | 448 | 0.52 |
| 200-residue pieces of the shuffled proteins of 500 or more residues | 10 | 203 | 1567 | 2030 | 0.77 |
| 200-residue pieces of the shuffled proteins of 500 or more residues | 1 | 203 | 174 | 203 | 0.86 |
| 300-residue pieces of the shuffled proteins of 500 or more residues | 10 | 119 | 1071 | 1190 | 0.90 |
| 300-residue pieces of the shuffled proteins of 500 or more residues | 1 | 119 | 105 | 119 | 0.88 |

**Not measured**

Values smaller than 0.005 round to 0.00. Parentheses show the counts for fewer than ten pairs. Only HP has a fit on shuffled sequences here. Only protein20 has the fixed closed form. The gbmr4 table has no other draw for this search. Protein20 has no second seed for this search. See Part B for the additional alphabets and flags.

## S4. The rule `pair` gives too many matches for reversed yeast proteins and membrane proteins.

**What the marks are**

Measured black circles show the default rule, squares the rule `pair`, and triangles the rule `region-scaled`. The rules estimate the chance of a residue match from the length-adjusted region, the whole pair or the region with the full overlap factor, respectively. Thin lines show a computed approximate 95% range from counting noise, (found ± 1.96 √found) / expected. The grey band covers 0.80 to 1.25. The grey line marks 1.00. A red dashed line marks 1.25. Red rings flag larger values. Upper and lower tracks show E ≤ 10 and E ≤ 1. Arrows give the off-axis values.

**What to see**

At E ≤ 10, HP gives 0.77 for reversed yeast under the default rule and 1.40 under the rule `pair`. Among pairs without a shared annotation, the rule `region-scaled` gives 0.99 overall. It gives 1.90 when both proteins have a membrane segment. The rule `pair` gives 4.49 for those pairs.

**Measured or computed, and from which table**

The 25 December 2026 searches used kmerseek 0.6.1 at `3eb942c`. In `found_over_expected_all_runs.csv`, each `stem` identifies one search. The tables below give `n_queries`, `pairs_found`, `pairs_expected` and `found_over_expected`. For real queries, the three `homolog-labels/real*.hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv` files give `n_queries`, `found_not_loose`, `expected_not_loose` and `found_over_expected_not_loose`. The split uses `p3b/membrane_pairs_real_and_reversed.tsv` and its `both_membrane_` and `other_` columns for found, expected and ratio. Both membrane ranges use the supplied low95 and high95. Query counts refer to the full search.

| Search or group | Cutoff | Queries | Found | Expected | Ratio |
|---|---:|---:|---:|---:|---:|
| HP Shuffled yeast default | 10 | 759 | 5236 | 7590 | 0.69 |
| HP Shuffled yeast default | 1 | 759 | 498 | 759 | 0.66 |
| HP Shuffled yeast the rule pair | 10 | 759 | 7437 | 7590 | 0.98 |
| HP Shuffled yeast the rule pair | 1 | 759 | 732 | 759 | 0.96 |
| HP Shuffled yeast the rule region-scaled | 10 | 759 | 6374 | 7590 | 0.84 |
| HP Shuffled yeast the rule region-scaled | 1 | 759 | 651 | 759 | 0.86 |
| HP Random, yeast composition default | 10 | 759 | 5479 | 7590 | 0.72 |
| HP Random, yeast composition default | 1 | 759 | 523 | 759 | 0.69 |
| HP Random, yeast composition the rule pair | 10 | 759 | 7558 | 7590 | 1.00 |
| HP Random, yeast composition the rule pair | 1 | 759 | 785 | 759 | 1.03 |
| HP Reversed real yeast default | 10 | 759 | 5844 | 7590 | 0.77 |
| HP Reversed real yeast default | 1 | 759 | 518 | 759 | 0.68 |
| HP Reversed real yeast the rule pair | 10 | 759 | 10646 | 7590 | 1.40 |
| HP Reversed real yeast the rule pair | 1 | 759 | 1229 | 759 | 1.62 |
| HP Reversed real yeast the rule region-scaled | 10 | 759 | 7624 | 7590 | 1.00 |
| HP Reversed real yeast the rule region-scaled | 1 | 759 | 745 | 759 | 0.98 |
| HP Real, no shared annotation default | 10 | 759 | 5788 | 7534.604332 | 0.77 |
| HP Real, no shared annotation default | 1 | 759 | 557 | 753.4604332 | 0.74 |
| HP Real, no shared annotation the rule pair | 10 | 759 | 10506 | 7534.604332 | 1.39 |
| HP Real, no shared annotation the rule pair | 1 | 759 | 1252 | 753.4604332 | 1.66 |
| HP Real, no shared annotation the rule region-scaled | 10 | 759 | 7427 | 7534.604332 | 0.99 |
| HP Real, no shared annotation the rule region-scaled | 1 | 759 | 771 | 753.4604332 | 1.02 |
| HP Both proteins in membranes default | 10 | 759 | 453 | 429.2019 | 1.06 |
| HP Both proteins in membranes default | 1 | 759 | 51 | 42.9202 | 1.19 |
| HP Both proteins in membranes the rule pair | 10 | 759 | 1925 | 429.2019 | 4.49 |
| HP Both proteins in membranes the rule pair | 1 | 759 | 269 | 42.9202 | 6.27 |
| HP Both proteins in membranes the rule region-scaled | 10 | 759 | 816 | 429.2019 | 1.90 |
| HP Both proteins in membranes the rule region-scaled | 1 | 759 | 102 | 42.9202 | 2.38 |
| HP All other pairs default | 10 | 759 | 5335 | 7105.4024 | 0.75 |
| HP All other pairs default | 1 | 759 | 506 | 710.5402 | 0.71 |
| HP All other pairs the rule pair | 10 | 759 | 8581 | 7105.4024 | 1.21 |
| HP All other pairs the rule pair | 1 | 759 | 983 | 710.5402 | 1.38 |
| HP All other pairs the rule region-scaled | 10 | 759 | 6611 | 7105.4024 | 0.93 |
| HP All other pairs the rule region-scaled | 1 | 759 | 669 | 710.5402 | 0.94 |
| gbmr4 Shuffled yeast default | 10 | 380 | 2722 | 3800 | 0.72 |
| gbmr4 Shuffled yeast default | 1 | 380 | 207 | 380 | 0.54 |
| gbmr4 Shuffled yeast the rule pair | 10 | 190 | 1632 | 1900 | 0.86 |
| gbmr4 Shuffled yeast the rule pair | 1 | 190 | 179 | 190 | 0.94 |
| gbmr4 Shuffled yeast the rule region-scaled | 10 | 190 | 1508 | 1900 | 0.79 |
| gbmr4 Shuffled yeast the rule region-scaled | 1 | 190 | 129 | 190 | 0.68 |
| gbmr4 Reversed real yeast default | 10 | 190 | 1461 | 1900 | 0.77 |
| gbmr4 Reversed real yeast default | 1 | 190 | 113 | 190 | 0.59 |
| gbmr4 Reversed real yeast the rule pair | 10 | 190 | 2690 | 1900 | 1.42 |
| gbmr4 Reversed real yeast the rule pair | 1 | 190 | 433 | 190 | 2.28 |
| gbmr4 Reversed real yeast the rule region-scaled | 10 | 190 | 1582 | 1900 | 0.83 |
| gbmr4 Reversed real yeast the rule region-scaled | 1 | 190 | 131 | 190 | 0.69 |

**Not measured**

No HP random yeast search used the rule `region-scaled`. For gbmr4, only shuffled and reversed yeast were available for this comparison.

## S5. Different calibration proteins change the fitted scale and slope.

**What the marks are**

Black and teal circles show measured fits on database proteins and shuffled copies, respectively. Seed numbers identify the draw. The arrow marks a value below the reporting limit. An open grey circle gives the computed closed-form K. The dashed grey line gives the computed slope of 1.

**What to see**

For HP on E. coli, K ranges from 0.0066 to 0.0171 across the four default draws. For protein20 on E. coli, the fitted slope ranges from 0.404 to 0.835. The closed-form K is 0.9282.

**Measured or computed, and from which table**

The 25 December 2026 searches used kmerseek 0.6.1 at `3eb942c`. The completed rows of `xC/calibrations.csv` supply `K` and `r_database` by setting, database and seed. The default rows of `fitted_constants_per_index.csv` supply `closed_form_K_computed`. These constants describe the fit. Later rows show the first seed on E. coli for each additional alphabet.


**Not measured**

The completed rows include seed 2 only for HP on E. coli. Only that setting has shuffled fits in this table. Arrows on later slopes show values outside the axis.

## S6. Whole raw scores separate the protein20 counts from the two predicted lines.

**What the marks are**

Black circles count measured pairs. Open grey circles and the dashed line give the computed closed form. The indigo line gives the computed default fit at the database’s λ, the score conversion factor. kmerseek itself uses each region’s own λ. The dotted area marks incomplete counts. Zero counts cannot appear on the log axis.

**What to see**

A raw score is the number of matches minus twice the number of mismatches. At score 7 or higher in panel a, 8,974 pairs give 0.74 of the 12,179 pairs predicted by the closed form. At score 9 or higher, 36 pairs remain compared with 45.9 from the closed form and 712 from the fitted line.

**Measured or computed, and from which table**

The 25 December 2026 searches used kmerseek 0.6.1 at `3eb942c`. In `protein20/protein20_pairs_by_raw_score_with_lines.csv`, the columns are `raw_score_at_least`, `pairs_found_measured`, `closed_form_pairs_in_source_table_computed` and `fitted_line_pairs_computed`. The cutoff below is the minimum raw score and expected means the closed form.

| Search or group | Cutoff | Queries | Found | Expected | Ratio |
|---|---:|---:|---:|---:|---:|
| base.protein20.ecoli_shuffled.ecoli | 5 | 4403 | 195642 | 1488510 | 0.13 |
| base.protein20.ecoli_shuffled.ecoli | 6 | 4403 | 104290 | 91417.6 | 1.14 |
| base.protein20.ecoli_shuffled.ecoli | 7 | 4403 | 7142 | 5614.47 | 1.27 |
| base.protein20.ecoli_shuffled.ecoli | 8 | 4403 | 517 | 344.816 | 1.50 |
| base.protein20.ecoli_shuffled.ecoli | 9 | 4403 | 63 | 21.1771 | 2.97 |
| base.protein20.ecoli_shuffled.ecoli | 10 | 4403 | 18 | 1.30061 | 13.84 |
| base.protein20.ecoli_shuffled.ecoli | 11 | 4403 | 9 | 0.0798775 | 112.67 |
| base.protein20.ecoli_shuffled.ecoli | 12 | 4403 | 4 | 0.00490573 | 815.37 |
| base.protein20.ecoli_shuffled.yeast | 5 | 4403 | 174940 | 2944820 | 0.06 |
| base.protein20.ecoli_shuffled.yeast | 6 | 4403 | 148895 | 177501 | 0.84 |
| base.protein20.ecoli_shuffled.yeast | 7 | 4403 | 9056 | 10699 | 0.85 |
| base.protein20.ecoli_shuffled.yeast | 8 | 4403 | 526 | 644.888 | 0.82 |
| base.protein20.ecoli_shuffled.yeast | 9 | 4403 | 23 | 38.871 | 0.59 |
| base.protein20.ecoli_shuffled.yeast | 10 | 4403 | 2 | 2.34298 | 0.85 |
| base.protein20.ecoli_shuffled.yeast | 11 | 4403 | 0 | 0.141224 | 0.00 |
| base.protein20.ecoli_shuffled.yeast | 12 | 4403 | 0 | 0.00851239 | 0.00 |
| base.protein20.yeast_shuffled.ecoli | 5 | 6067 | 256238 | 3228870 | 0.08 |
| base.protein20.yeast_shuffled.ecoli | 6 | 6067 | 147806 | 198303 | 0.75 |
| base.protein20.yeast_shuffled.ecoli | 7 | 6067 | 8974 | 12178.9 | 0.74 |
| base.protein20.yeast_shuffled.ecoli | 8 | 6067 | 531 | 747.976 | 0.71 |
| base.protein20.yeast_shuffled.ecoli | 9 | 6067 | 36 | 45.9374 | 0.78 |
| base.protein20.yeast_shuffled.ecoli | 10 | 6067 | 3 | 2.82128 | 1.06 |
| base.protein20.yeast_shuffled.ecoli | 11 | 6067 | 0 | 0.17327 | 0.00 |
| base.protein20.yeast_shuffled.ecoli | 12 | 6067 | 0 | 0.0106415 | 0.00 |

**Not measured**

The files retain only pairs with E ≤ 100 and at least two shared k-mers. Scores 5 and 6 therefore have incomplete counts.

## S7. Random proteins show how calibration depends on length and whole score steps.

**What the marks are**

Black circles show measured counts divided by computed expectations. In c, black-edged grey circles show the new automatic protein20 control. It used 551 queries, compared with 4,403 for the original default. The random seeds also differ, so these measurements cannot isolate the effect of calibration. Open circles give agreement with the computed exact-run count in d. Lines join the same search. Thin lines show a computed approximate 95% range from counting noise, (found ± 1.96 √found) / expected. The grey band covers 0.80 to 1.25. The grey line marks 1.00. A red dashed line marks 1.25. Red rings flag larger values. Arrows mark values below 0.10. A count in parentheses identifies fewer than ten pairs. Daggers mark later controls. The lower plots show cutoff on the left and length on the right.

**What to see**

For random E. coli composition on both sides, HP gives 0.83 at E ≤ 10. The ratio ranges from 0.51 to 1.09 by query length. For protein20, the whole-score ratios at 6, 7 and 8 points are 0.98, 0.98 and 0.96. An earlier summary reported 0.99, 1.00 and 0.99 from a table outside the archive.

**Measured or computed, and from which table**

The 25 December 2026 searches used kmerseek 0.6.1 at `3eb942c`. In `found_over_expected_all_runs.csv`, each `stem` identifies one search. The tables below give `n_queries`, `pairs_found`, `pairs_expected` and `found_over_expected`. The first three columns follow the query and database compositions in their headings. The fourth uses the first pairing. Panel d divides measured regions by the computed number of exact runs, stretches without mismatches. It uses `protein20/kmerseek_files_by_raw_score.tsv`, columns `in_file_regions`, `exact_runs_without_mismatch_ends_counted` and `regions_over_exact_runs`. The final six rows count regions at the minimum score shown. A positive ratio below 0.005 rounds to 0.00. The lower panels use the four length groups from shortest to longest.

| Search or group | Cutoff | Queries | Found | Expected | Ratio |
|---|---:|---:|---:|---:|---:|
| known.hp_lehninger2.ecoli_iidq.sub8.ecoli_iid | 100 | 551 | 47247 | 55100 | 0.86 |
| known.hp_lehninger2.ecoli_iidq.sub8.ecoli_iid | 10 | 551 | 4592 | 5510 | 0.83 |
| known.hp_lehninger2.ecoli_iidq.sub8.ecoli_iid | 1 | 551 | 404 | 551 | 0.73 |
| known.hp_lehninger2.ecoli_iidq.sub8.ecoli_iid | 0.1 | 551 | 32 | 55.1 | 0.58 |
| known.hp_lehninger2.ecoli_iidq.sub8.ecoli_iid under 150 | 10 | 134 | 686 | 1340 | 0.51 |
| known.hp_lehninger2.ecoli_iidq.sub8.ecoli_iid 150-299 | 10 | 194 | 1675 | 1940 | 0.86 |
| known.hp_lehninger2.ecoli_iidq.sub8.ecoli_iid 300-499 | 10 | 156 | 1504 | 1560 | 0.96 |
| known.hp_lehninger2.ecoli_iidq.sub8.ecoli_iid 500+ | 10 | 67 | 727 | 670 | 1.09 |
| known.hp_lehninger2.yeast_iidq.sub8.ecoli_iid | 100 | 759 | 55464 | 75900 | 0.73 |
| known.hp_lehninger2.yeast_iidq.sub8.ecoli_iid | 10 | 759 | 4929 | 7590 | 0.65 |
| known.hp_lehninger2.yeast_iidq.sub8.ecoli_iid | 1 | 759 | 442 | 759 | 0.58 |
| known.hp_lehninger2.yeast_iidq.sub8.ecoli_iid | 0.1 | 759 | 27 | 75.9 | 0.36 |
| known.hp_lehninger2.ecoli_iidq.sub8.yeast_iid | 100 | 551 | 38789 | 55100 | 0.70 |
| known.hp_lehninger2.ecoli_iidq.sub8.yeast_iid | 10 | 551 | 3566 | 5510 | 0.65 |
| known.hp_lehninger2.ecoli_iidq.sub8.yeast_iid | 1 | 551 | 312 | 551 | 0.57 |
| known.hp_lehninger2.ecoli_iidq.sub8.yeast_iid | 0.1 | 551 | 27 | 55.1 | 0.49 |
| known.gbmr4.ecoli_iidq.sub16.ecoli_iid | 100 | 276 | 27620 | 27600 | 1.00 |
| known.gbmr4.ecoli_iidq.sub16.ecoli_iid | 10 | 276 | 2666 | 2760 | 0.97 |
| known.gbmr4.ecoli_iidq.sub16.ecoli_iid | 1 | 276 | 237 | 276 | 0.86 |
| known.gbmr4.ecoli_iidq.sub16.ecoli_iid | 0.1 | 276 | 17 | 27.6 | 0.62 |
| known.gbmr4.ecoli_iidq.sub16.ecoli_iid under 150 | 10 | 67 | 545 | 670 | 0.81 |
| known.gbmr4.ecoli_iidq.sub16.ecoli_iid 150-299 | 10 | 99 | 1002 | 990 | 1.01 |
| known.gbmr4.ecoli_iidq.sub16.ecoli_iid 300-499 | 10 | 74 | 717 | 740 | 0.97 |
| known.gbmr4.ecoli_iidq.sub16.ecoli_iid 500+ | 10 | 36 | 402 | 360 | 1.12 |
| known.protein20.ecoli_iidq.ecoli_iid | 100 | 4403 | 138664 | 440300 | 0.31 |
| known.protein20.ecoli_iidq.ecoli_iid | 10 | 4403 | 45802 | 44030 | 1.04 |
| known.protein20.ecoli_iidq.ecoli_iid | 1 | 4403 | 1705 | 4403 | 0.39 |
| known.protein20.ecoli_iidq.ecoli_iid | 0.1 | 4403 | 45 | 440.3 | 0.10 |
| known.protein20.ecoli_iidq.ecoli_iid under 150 | 10 | 1015 | 5848 | 10150 | 0.58 |
| known.protein20.ecoli_iidq.ecoli_iid 150-299 | 10 | 1455 | 20487 | 14550 | 1.41 |
| known.protein20.ecoli_iidq.ecoli_iid 300-499 | 10 | 1349 | 17736 | 13490 | 1.31 |
| known.protein20.ecoli_iidq.ecoli_iid 500+ | 10 | 584 | 1731 | 5840 | 0.30 |
| known.protein20.yeast_iidq.ecoli_iid | 100 | 6067 | 199045 | 606700 | 0.33 |
| known.protein20.yeast_iidq.ecoli_iid | 10 | 6067 | 51847 | 60670 | 0.85 |
| known.protein20.yeast_iidq.ecoli_iid | 1 | 6067 | 1912 | 6067 | 0.32 |
| known.protein20.yeast_iidq.ecoli_iid | 0.1 | 6067 | 63 | 606.7 | 0.10 |
| known.protein20.ecoli_iidq.yeast_iid | 100 | 4403 | 237485 | 440300 | 0.54 |
| known.protein20.ecoli_iidq.yeast_iid | 10 | 4403 | 19494 | 44030 | 0.44 |
| known.protein20.ecoli_iidq.yeast_iid | 1 | 4403 | 137 | 4403 | 0.03 |
| known.protein20.ecoli_iidq.yeast_iid | 0.1 | 4403 | 1 | 440.3 | 0.00 |
| default.dayhoff6.known | 100 | 551 | 19068 | 55100 | 0.35 |
| default.dayhoff6.known | 10 | 551 | 4281 | 5510 | 0.78 |
| default.dayhoff6.known | 1 | 551 | 347 | 551 | 0.63 |
| default.dayhoff6.known | 0.1 | 551 | 28 | 55.1 | 0.51 |
| default.dayhoff6.known under 150 | 10 | 119 | 667 | 1190 | 0.56 |
| default.dayhoff6.known 150-299 | 10 | 199 | 1658 | 1990 | 0.83 |
| default.dayhoff6.known 300-499 | 10 | 168 | 1425 | 1680 | 0.85 |
| default.dayhoff6.known 500+ | 10 | 65 | 531 | 650 | 0.82 |
| default.hp_thomas_dill2.known | 100 | 551 | 54199 | 55100 | 0.98 |
| default.hp_thomas_dill2.known | 10 | 551 | 5002 | 5510 | 0.91 |
| default.hp_thomas_dill2.known | 1 | 551 | 405 | 551 | 0.74 |
| default.hp_thomas_dill2.known | 0.1 | 551 | 49 | 55.1 | 0.89 |
| default.hp_thomas_dill2.known under 150 | 10 | 119 | 683 | 1190 | 0.57 |
| default.hp_thomas_dill2.known 150-299 | 10 | 199 | 1888 | 1990 | 0.95 |
| default.hp_thomas_dill2.known 300-499 | 10 | 168 | 1730 | 1680 | 1.03 |
| default.hp_thomas_dill2.known 500+ | 10 | 65 | 701 | 650 | 1.08 |
| default.hp_kyte_doolittle2.known | 100 | 551 | 48998 | 55100 | 0.89 |
| default.hp_kyte_doolittle2.known | 10 | 551 | 4855 | 5510 | 0.88 |
| default.hp_kyte_doolittle2.known | 1 | 551 | 477 | 551 | 0.87 |
| default.hp_kyte_doolittle2.known | 0.1 | 551 | 39 | 55.1 | 0.71 |
| default.hp_kyte_doolittle2.known under 150 | 10 | 119 | 577 | 1190 | 0.48 |
| default.hp_kyte_doolittle2.known 150-299 | 10 | 199 | 1782 | 1990 | 0.90 |
| default.hp_kyte_doolittle2.known 300-499 | 10 | 168 | 1755 | 1680 | 1.04 |
| default.hp_kyte_doolittle2.known 500+ | 10 | 65 | 741 | 650 | 1.14 |
| default.hp_thomas_dill_no_c2.known | 100 | 551 | 48277 | 55100 | 0.88 |
| default.hp_thomas_dill_no_c2.known | 10 | 551 | 5130 | 5510 | 0.93 |
| default.hp_thomas_dill_no_c2.known | 1 | 551 | 503 | 551 | 0.91 |
| default.hp_thomas_dill_no_c2.known | 0.1 | 551 | 68 | 55.1 | 1.23 |
| default.hp_thomas_dill_no_c2.known under 150 | 10 | 119 | 656 | 1190 | 0.55 |
| default.hp_thomas_dill_no_c2.known 150-299 | 10 | 199 | 1900 | 1990 | 0.95 |
| default.hp_thomas_dill_no_c2.known 300-499 | 10 | 168 | 1813 | 1680 | 1.08 |
| default.hp_thomas_dill_no_c2.known 500+ | 10 | 65 | 761 | 650 | 1.17 |
| default.hp_lehninger_c_nonpolar2.known | 100 | 551 | 46056 | 55100 | 0.84 |
| default.hp_lehninger_c_nonpolar2.known | 10 | 551 | 4885 | 5510 | 0.89 |
| default.hp_lehninger_c_nonpolar2.known | 1 | 551 | 475 | 551 | 0.86 |
| default.hp_lehninger_c_nonpolar2.known | 0.1 | 551 | 45 | 55.1 | 0.82 |
| default.hp_lehninger_c_nonpolar2.known under 150 | 10 | 119 | 571 | 1190 | 0.48 |
| default.hp_lehninger_c_nonpolar2.known 150-299 | 10 | 199 | 1821 | 1990 | 0.92 |
| default.hp_lehninger_c_nonpolar2.known 300-499 | 10 | 168 | 1795 | 1680 | 1.07 |
| default.hp_lehninger_c_nonpolar2.known 500+ | 10 | 65 | 698 | 650 | 1.07 |
| default.hp_lehninger_hpc3.known | 100 | 551 | 61112 | 55100 | 1.11 |
| default.hp_lehninger_hpc3.known | 10 | 551 | 4566 | 5510 | 0.83 |
| default.hp_lehninger_hpc3.known | 1 | 551 | 441 | 551 | 0.80 |
| default.hp_lehninger_hpc3.known | 0.1 | 551 | 39 | 55.1 | 0.71 |
| default.hp_lehninger_hpc3.known under 150 | 10 | 119 | 644 | 1190 | 0.54 |
| default.hp_lehninger_hpc3.known 150-299 | 10 | 199 | 1709 | 1990 | 0.86 |
| default.hp_lehninger_hpc3.known 300-499 | 10 | 168 | 1572 | 1680 | 0.94 |
| default.hp_lehninger_hpc3.known 500+ | 10 | 65 | 641 | 650 | 0.99 |
| default.hp_pbotc_1st_ed2.known | 100 | 551 | 53064 | 55100 | 0.96 |
| default.hp_pbotc_1st_ed2.known | 10 | 551 | 5376 | 5510 | 0.98 |
| default.hp_pbotc_1st_ed2.known | 1 | 551 | 461 | 551 | 0.84 |
| default.hp_pbotc_1st_ed2.known | 0.1 | 551 | 33 | 55.1 | 0.60 |
| default.hp_pbotc_1st_ed2.known under 150 | 10 | 119 | 730 | 1190 | 0.61 |
| default.hp_pbotc_1st_ed2.known 150-299 | 10 | 199 | 1981 | 1990 | 1.00 |
| default.hp_pbotc_1st_ed2.known 300-499 | 10 | 168 | 1907 | 1680 | 1.14 |
| default.hp_pbotc_1st_ed2.known 500+ | 10 | 65 | 758 | 650 | 1.17 |
| default.hp_pbotc_1st_ed_hpc3.known | 100 | 551 | 48497 | 55100 | 0.88 |
| default.hp_pbotc_1st_ed_hpc3.known | 10 | 551 | 4631 | 5510 | 0.84 |
| default.hp_pbotc_1st_ed_hpc3.known | 1 | 551 | 484 | 551 | 0.88 |
| default.hp_pbotc_1st_ed_hpc3.known | 0.1 | 551 | 52 | 55.1 | 0.94 |
| default.hp_pbotc_1st_ed_hpc3.known under 150 | 10 | 119 | 609 | 1190 | 0.51 |
| default.hp_pbotc_1st_ed_hpc3.known 150-299 | 10 | 199 | 1657 | 1990 | 0.83 |
| default.hp_pbotc_1st_ed_hpc3.known 300-499 | 10 | 168 | 1647 | 1680 | 0.98 |
| default.hp_pbotc_1st_ed_hpc3.known 500+ | 10 | 65 | 718 | 650 | 1.10 |
| default.polarity4.known | 100 | 551 | 59311 | 55100 | 1.08 |
| default.polarity4.known | 10 | 551 | 5349 | 5510 | 0.97 |
| default.polarity4.known | 1 | 551 | 443 | 551 | 0.80 |
| default.polarity4.known | 0.1 | 551 | 47 | 55.1 | 0.85 |
| default.polarity4.known under 150 | 10 | 119 | 937 | 1190 | 0.79 |
| default.polarity4.known 150-299 | 10 | 199 | 2012 | 1990 | 1.01 |
| default.polarity4.known 300-499 | 10 | 168 | 1718 | 1680 | 1.02 |
| default.polarity4.known 500+ | 10 | 65 | 682 | 650 | 1.05 |
| default.aro_hyd_chg_pol4.known | 100 | 551 | 48111 | 55100 | 0.87 |
| default.aro_hyd_chg_pol4.known | 10 | 551 | 4796 | 5510 | 0.87 |
| default.aro_hyd_chg_pol4.known | 1 | 551 | 441 | 551 | 0.80 |
| default.aro_hyd_chg_pol4.known | 0.1 | 551 | 63 | 55.1 | 1.14 |
| default.aro_hyd_chg_pol4.known under 150 | 10 | 119 | 873 | 1190 | 0.73 |
| default.aro_hyd_chg_pol4.known 150-299 | 10 | 199 | 1785 | 1990 | 0.90 |
| default.aro_hyd_chg_pol4.known 300-499 | 10 | 168 | 1524 | 1680 | 0.91 |
| default.aro_hyd_chg_pol4.known 500+ | 10 | 65 | 614 | 650 | 0.94 |
| default.aro_hyd_arg_chg_pol5.known | 100 | 551 | 40283 | 55100 | 0.73 |
| default.aro_hyd_arg_chg_pol5.known | 10 | 551 | 5060 | 5510 | 0.92 |
| default.aro_hyd_arg_chg_pol5.known | 1 | 551 | 525 | 551 | 0.95 |
| default.aro_hyd_arg_chg_pol5.known | 0.1 | 551 | 63 | 55.1 | 1.14 |
| default.aro_hyd_arg_chg_pol5.known under 150 | 10 | 119 | 838 | 1190 | 0.70 |
| default.aro_hyd_arg_chg_pol5.known 150-299 | 10 | 199 | 1861 | 1990 | 0.94 |
| default.aro_hyd_arg_chg_pol5.known 300-499 | 10 | 168 | 1680 | 1680 | 1.00 |
| default.aro_hyd_arg_chg_pol5.known 500+ | 10 | 65 | 681 | 650 | 1.05 |
| default.wwmj5.known | 100 | 551 | 22166 | 55100 | 0.40 |
| default.wwmj5.known | 10 | 551 | 4979 | 5510 | 0.90 |
| default.wwmj5.known | 1 | 551 | 559 | 551 | 1.01 |
| default.wwmj5.known | 0.1 | 551 | 54 | 55.1 | 0.98 |
| default.wwmj5.known under 150 | 10 | 119 | 766 | 1190 | 0.64 |
| default.wwmj5.known 150-299 | 10 | 199 | 1840 | 1990 | 0.92 |
| default.wwmj5.known 300-499 | 10 | 168 | 1701 | 1680 | 1.01 |
| default.wwmj5.known 500+ | 10 | 65 | 672 | 650 | 1.03 |
| default.gbmr7.known | 100 | 551 | 195 | 55100 | 0.00 |
| default.gbmr7.known | 10 | 551 | 1 | 5510 | 0.00 |
| default.gbmr7.known | 1 | 551 | 0 | 551 | 0.00 |
| default.gbmr7.known | 0.1 | 551 | 0 | 55.1 | 0.00 |
| default.gbmr7.known under 150 | 10 | 119 | 1 | 1190 | 0.00 |
| default.gbmr7.known 150-299 | 10 | 199 | 0 | 1990 | 0.00 |
| default.gbmr7.known 300-499 | 10 | 168 | 0 | 1680 | 0.00 |
| default.gbmr7.known 500+ | 10 | 65 | 0 | 650 | 0.00 |
| default.funcgroups8.known | 100 | 551 | 8504 | 55100 | 0.15 |
| default.funcgroups8.known | 10 | 551 | 3435 | 5510 | 0.62 |
| default.funcgroups8.known | 1 | 551 | 501 | 551 | 0.91 |
| default.funcgroups8.known | 0.1 | 551 | 50 | 55.1 | 0.91 |
| default.funcgroups8.known under 150 | 10 | 119 | 359 | 1190 | 0.30 |
| default.funcgroups8.known 150-299 | 10 | 199 | 1169 | 1990 | 0.59 |
| default.funcgroups8.known 300-499 | 10 | 168 | 1303 | 1680 | 0.78 |
| default.funcgroups8.known 500+ | 10 | 65 | 604 | 650 | 0.93 |
| auto.protein20.known | 100 | 551 | 10662 | 55100 | 0.19 |
| auto.protein20.known | 10 | 551 | 1102 | 5510 | 0.20 |
| auto.protein20.known | 1 | 551 | 121 | 551 | 0.22 |
| auto.protein20.known | 0.1 | 551 | 17 | 55.1 | 0.31 |
| auto.protein20.known under 150 | 10 | 119 | 417 | 1190 | 0.35 |
| auto.protein20.known 150-299 | 10 | 199 | 258 | 1990 | 0.13 |
| auto.protein20.known 300-499 | 10 | 168 | 263 | 1680 | 0.16 |
| auto.protein20.known 500+ | 10 | 65 | 164 | 650 | 0.25 |
| known.protein20.ecoli_iidq.ecoli_iid.parquet | 6 | 4403 | 87548 | 89302.1 | 0.98 |
| known.protein20.ecoli_iidq.ecoli_iid.parquet | 7 | 4403 | 5357 | 5469.02 | 0.98 |
| known.protein20.ecoli_iidq.ecoli_iid.parquet | 8 | 4403 | 321 | 335.322 | 0.96 |
| known.protein20.yeast_iidq.ecoli_iid.parquet | 6 | 6067 | 138304 | 139953 | 0.99 |
| known.protein20.yeast_iidq.ecoli_iid.parquet | 7 | 6067 | 7935 | 8105.99 | 0.98 |
| known.protein20.yeast_iidq.ecoli_iid.parquet | 8 | 6067 | 453 | 469.869 | 0.96 |

For `hp_pbotc_1st_ed2` at E ≤ 10, the pooled ratio is 0.98. It ranges from 0.61 below 150 residues to 1.17 at 500 residues or more.

**Not measured**

gbmr4 lacks both cross-species composition controls. See Part B for additional alphabets.

## Part B

On 2026-12-26 we used `84cda781` for the HP check and default searches.
The automatic closed form used `4cfd49b8` with `--ka-constants auto`.
The check repeats HP separately. It never replaces the December 25 series.
A dagger identifies later measurements.
The baseline used every eighth yeast protein (759 queries) shuffled with `shuffle_fasta_2mer.py`, seed 1, preserving adjacent residue counts.
The control used every eighth E. coli length (551 queries) with independently drawn residues, seed 1 for queries and seed 2 for the database.
The two columns give found over expected at E ≤ 10 with counts in parentheses.
All cutoffs and lengths are in `part_b_found_over_expected.csv` with the same count columns as the December 25 table.
The constants used for each search come from `part_b_fitted_constants.csv`, columns `K` and `r_database`.
The diagnostic column of `part_b_not_run.csv` records index messages.
Both fitted and computed constants support a search. A missing calibration stops that setting.

The search area by score length used `c6474b67` with `--ka-area score-length`.
It counts starting positions where the expected length of a chance match fits.
The fit with the search's k-mer filter used `f5a60cec` with `--ka-min-shared-kmers 2`.
It requires two shared k-mers during calibration as well as during the search.
For computed constants the fit range and residual columns are empty. The pair counts are measured.

| Alphabet | k | Search | Shuffled yeast | Random E. coli |
|---|---:|---|---|---|
| hp_lehninger2 | 15 | check | 0.69 (5215/7590) | 0.94 (5173/5510) |
| protein20 | 5 | auto | 0.24 (1788/7590) | 0.20 (1102/5510) |
| hp_lehninger2 | 15 | auto | 0.69 (5215/7590) | 0.94 (5173/5510) |
| gbmr4 | 10 | auto | 0.68 (5196/7590) | 0.94 (5167/5510) |
| protein20 | 5 | area | 0.76 (5805/7590) | 1.12 (6165/5510) |
| hp_lehninger2 | 15 | area | 0.68 (5142/7590) | 0.98 (5403/5510) |
| gbmr4 | 10 | area | 0.67 (5120/7590) | 0.95 (5249/5510) |
| protein20 | 5 | filter | 0.78 (5934/7590) | 1.12 (6193/5510) |
| hp_lehninger2 | 15 | filter | 0.70 (5318/7590) | 0.97 (5323/5510) |
| gbmr4 | 10 | filter | 0.69 (5212/7590) | 0.94 (5187/5510) |
| dayhoff6 | 10 | default | 0.65 (4955/7590) | 0.78 (4281/5510) |
| hp_thomas_dill2 | 15 | default | 0.71 (5387/7590) | 0.91 (5002/5510) |
| hp_kyte_doolittle2 | 15 | default | 0.86 (6497/7590) | 0.88 (4855/5510) |
| hp_thomas_dill_no_c2 | 15 | default | 0.73 (5564/7590) | 0.93 (5130/5510) |
| hp_lehninger_c_nonpolar2 | 15 | default | 0.58 (4438/7590) | 0.89 (4885/5510) |
| hp_lehninger_hpc3 | 15 | default | 0.64 (4869/7590) | 0.83 (4566/5510) |
| hp_pbotc_1st_ed2 | 15 | default | 0.86 (6553/7590) | 0.98 (5376/5510) |
| hp_pbotc_1st_ed_hpc3 | 15 | default | 0.76 (5735/7590) | 0.84 (4631/5510) |
| cys2 | 15 | default | not measured (no fit) | not measured (stopped after first index) |
| polarity4 | 10 | default | 0.00 (0/7590) | 0.97 (5349/5510) |
| aro_hyd_chg_pol4 | 10 | default | 0.74 (5580/7590) | 0.87 (4796/5510) |
| aro_hyd_arg_chg_pol5 | 10 | default | 0.75 (5719/7590) | 0.92 (5060/5510) |
| wwmj5 | 10 | default | 0.67 (5086/7590) | 0.90 (4979/5510) |
| gbmr7 | 10 | default | 0.00 (0/7590) | 0.00 (1/5510) |
| funcgroups8 | 10 | default | 0.11 (853/7590) | 0.62 (3435/5510) |
| sdm12 | 10 | default | not measured (no fit) | not measured (stopped after first index) |
| mmseqs12 | 10 | default | not measured (no fit) | not measured (stopped after first index) |
| wass14 | 10 | default | not measured (no fit) | not measured (stopped after first index) |
| hsdm17 | 10 | default | not measured (no fit) | not measured (stopped after first index) |
| uniprot18 | 10 | default | not measured (no fit) | not measured (stopped after first index) |
| massspec18 | 10 | default | not measured (no fit) | not measured (stopped after first index) |

### Constants chosen by the automatic method

| Alphabet | Database | Method | K | r |
|---|---|---|---:|---:|
| protein20 | E. coli | closed form | 0.9282 | 1 |
| protein20 | random, E. coli composition | closed form | 0.9288 | 1 |
| hp_lehninger2 | E. coli | fitted | 0.0131 | 0.946 |
| hp_lehninger2 | random, E. coli composition | fitted | 0.0172 | 0.966 |
| gbmr4 | E. coli | fitted | 0.0049 | 0.721 |
| gbmr4 | random, E. coli composition | fitted | 0.0171 | 0.811 |

### Random controls at all four cutoffs

The first four columns of numbers pool all 551 queries. The maximum covers four cutoffs and four length groups, using the unrounded ratios.
The limit is strict. A ratio above 1.25 excludes a setting under this check. A ratio below that limit can still be far below 1.
The same protein length groups can have few expected pairs at E ≤ 0.1, so the table includes the counts.
The reference is 1 for these pair counts. For protein20, see S6 and S7 for the separate whole-score comparison.

| Alphabet | Calibration | 100 | 10 | 1 | 0.1 | Maximum | Length | Cutoff | Found | Expected | Above 1.25 |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| hp_lehninger2 | check | 0.87 | 0.94 | 0.90 | 1.05 | 2.62 | 500+ | 0.1 | 17 | 6.5 | yes |
| protein20 | auto | 0.19 | 0.20 | 0.22 | 0.31 | 0.43 | 500+ | 100 | 2823 | 6500 | no |
| hp_lehninger2 | auto | 0.87 | 0.94 | 0.90 | 1.05 | 2.62 | 500+ | 0.1 | 17 | 6.5 | yes |
| gbmr4 | auto | 0.93 | 0.94 | 0.92 | 0.96 | 1.08 | 500+ | 1 | 70 | 65 | no |
| protein20 | area | 0.30 | 1.12 | 0.50 | 0.22 | 1.44 | 150-299 | 10 | 2867 | 1990 | yes |
| hp_lehninger2 | area | 0.85 | 0.98 | 1.25 | 3.70 | 13.28 | under 150 | 0.1 | 158 | 11.9 | yes |
| gbmr4 | area | 0.94 | 0.95 | 0.96 | 0.96 | 1.06 | 150-299 | 0.1 | 21 | 19.9 | no |
| protein20 | filter | 0.37 | 1.12 | 0.15 | 0.00 | 1.46 | 150-299 | 10 | 2907 | 1990 | yes |
| hp_lehninger2 | filter | 0.88 | 0.97 | 0.94 | 1.11 | 2.77 | 500+ | 0.1 | 18 | 6.5 | yes |
| gbmr4 | filter | 0.94 | 0.94 | 0.93 | 0.96 | 1.08 | 500+ | 10 | 701 | 650 | no |
| dayhoff6 | default | 0.35 | 0.78 | 0.63 | 0.51 | 0.85 | 300-499 | 10 | 1425 | 1680 | no |
| hp_thomas_dill2 | default | 0.98 | 0.91 | 0.74 | 0.89 | 1.23 | 500+ | 0.1 | 8 | 6.5 | no |
| hp_kyte_doolittle2 | default | 0.89 | 0.88 | 0.87 | 0.71 | 1.17 | 300-499 | 1 | 196 | 168 | no |
| hp_thomas_dill_no_c2 | default | 0.88 | 0.93 | 0.91 | 1.23 | 2.15 | 500+ | 0.1 | 14 | 6.5 | yes |
| hp_lehninger_c_nonpolar2 | default | 0.84 | 0.89 | 0.86 | 0.82 | 1.69 | 500+ | 0.1 | 11 | 6.5 | yes |
| hp_lehninger_hpc3 | default | 1.11 | 0.83 | 0.80 | 0.71 | 1.19 | 500+ | 100 | 7761 | 6500 | no |
| hp_pbotc_1st_ed2 | default | 0.96 | 0.98 | 0.84 | 0.60 | 1.20 | 500+ | 100 | 7798 | 6500 | no |
| hp_pbotc_1st_ed_hpc3 | default | 0.88 | 0.84 | 0.88 | 0.94 | 1.25 | 300-499 | 0.1 | 21 | 16.8 | no |
| polarity4 | default | 1.08 | 0.97 | 0.80 | 0.85 | 1.20 | 500+ | 100 | 7769 | 6500 | no |
| aro_hyd_chg_pol4 | default | 0.87 | 0.87 | 0.80 | 1.14 | 2.15 | 500+ | 0.1 | 14 | 6.5 | yes |
| aro_hyd_arg_chg_pol5 | default | 0.73 | 0.92 | 0.95 | 1.14 | 1.38 | 500+ | 0.1 | 9 | 6.5 | yes |
| wwmj5 | default | 0.40 | 0.90 | 1.01 | 0.98 | 1.31 | 300-499 | 0.1 | 22 | 16.8 | yes |
| gbmr7 | default | 0.00 | 0.00 | 0.00 | 0.00 | 0.01 | under 150 | 100 | 67 | 11900 | no |
| funcgroups8 | default | 0.15 | 0.62 | 0.91 | 0.91 | 1.16 | 150-299 | 0.1 | 23 | 19.9 | no |
