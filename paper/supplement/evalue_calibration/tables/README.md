# Tables for the supplementary figures on E-value calibration (kmerseek)

This guide covers only the original tables, from the searches of 25 December 2026. Later tables in this folder are described elsewhere:

- `part_b_*`: [part_b_status.md](part_b_status.md)
- `gbmr7_*`: [../gbmr7.md](../gbmr7.md)
- `stop_*`, `stopping.md` and the `*-search.tsv` lists: [../stopping.md](../stopping.md)
- `alphabets.csv` (the k-mer size for each alphabet) and `new_calibrations.csv` (the commits used): [../README.md](../README.md)

Every number in the original tables is **measured kmerseek output of 25 December 2026** unless its column or its file note says **COMPUTED**.
Binary: kmerseek 0.6.1, commit `3eb942c`. Proteomes: UniProt UP000000625 (E. coli K-12, 4,403 entries) and UP000002311 (yeast, 6,067 entries), fetched that day.
kmerseek's database size n counts each different sequence once: 1,345,532 residues (E. coli), 2,916,182 (yeast).

Three kmerseek settings were measured in the original searches: HP (`hp_lehninger2`, k = 15), `gbmr4` (k = 10), `protein20` (k = 5).

**Found over expected** = query-target pairs whose lowest region E-value is at or below the cutoff, divided by cutoff x number of queries searched. 1 means the E-values are right; above 1 means they are too low.
For real queries this count includes true relatives; the count among pairs with no shared annotation is in `homolog-labels/`.
For protein20 with the closed form (runs ending in 093) the plain count reads about 0.34 even when the E-values are right, because whole raw scores jump 16-fold per point (column `model_step_factor` in `comparisons/overview_by_setting_query_kind_rule_fit.csv`, COMPUTED).

Units below marked with a star (*) were assigned from the column name and the values by a script, not by hand; the hand-written ones have none.

## Folder `comparisons/`

Copied from the report's `tables/search-analysis/_comparisons/`, made at 5:57 p.m. on 25 Dec 2026, BEFORE the last searches finished: they miss the late searches. Use `found_over_expected_all_runs.csv` for found over expected; use these for 95% intervals, the fit read from the rows, and `model_step_factor` (COMPUTED).

### `comparisons/all_runs_found_over_expected.csv` (574 rows)

- `entry`: text*
- `run`: text*
- `alphabet`: text*
- `setting`: text*
- `queries`: text*
- `target`: text*
- `variant`: text*
- `label`: text*
- `query_species`: text*
- `query_kind`: text*
- `target_species`: text*
- `target_kind`: text*
- `same_species`: text*
- `n_queries`: count*
- `cutoff`: E-value (expected count)*
- `expected_pairs`: count*
- `found_pairs`: count*
- `found_over_expected`: ratio or share, no unit*
- `ratio_poisson95_low`: ratio or share, no unit*
- `ratio_poisson95_high`: ratio or share, no unit*
- `ratio_query_resampling95_low`: ratio or share, no unit*
- `ratio_query_resampling95_high`: ratio or share, no unit*
- `K_from_rows`: K, no unit*
- `r_database_from_rows`: r_database, no unit*
- `min_shared_kmers`: ratio or share, no unit*

### `comparisons/all_runs_summary.csv` (57 rows)

- `entry`: text*
- `run`: text*
- `alphabet`: text*
- `setting`: text*
- `queries`: text*
- `target`: text*
- `variant`: text*
- `label`: text*
- `n_queries`: count*
- `rows_total`: count*
- `pairs`: count*
- `K_from_rows`: K, no unit*
- `r_database_from_rows`: r_database, no unit*
- `n_database_from_rows`: residues*
- `fit_x_low`: nats*
- `fit_x_high`: nats*
- `fit_stop_x`: nats*
- `x_where_E_is_10_for_median_query`: E-value (expected count)*
- `x_where_E_is_1_for_median_query`: E-value (expected count)*
- `pr_same_database_against_itself_from_fasta`: probability*
- `pr_same_queries_against_database_from_fasta`: probability*
- `found_at_E_le_100`: count*
- `found_over_expected_at_E_le_100`: ratio or share, no unit*
- `found_at_E_le_10`: count*
- `found_over_expected_at_E_le_10`: ratio or share, no unit*
- `found_at_E_le_1`: count*
- `found_over_expected_at_E_le_1`: ratio or share, no unit*
- `found_at_E_le_0.1`: count*
- `found_over_expected_at_E_le_0.1`: ratio or share, no unit*
- `found_at_E_le_0.01`: count*
- `found_over_expected_at_E_le_0.01`: ratio or share, no unit*
- `found_at_E_le_0.001`: count*
- `found_over_expected_at_E_le_0.001`: ratio or share, no unit*
- `slope_measured_in_test_10_to_1`: ratio or share, no unit*
- `slope_delta_method95_low`: ratio or share, no unit*
- `slope_delta_method95_high`: ratio or share, no unit*
- `slope_query_resampling95_low`: ratio or share, no unit*
- `slope_query_resampling95_high`: ratio or share, no unit*
- `regions_per_pair_at_E_le_10`: E-value (expected count)*
- `share_of_pairs_with_more_than_one_region_at_E_le_10`: ratio or share, no unit*
- `x_check_max_abs_diff_printed_constants_nats`: nats*
- `x_check_max_abs_diff_recovered_constants_nats`: ratio or share, no unit*

### `comparisons/decision_rules.csv` (83 rows)

- `rule`: text*
- `setting`: text*
- `queries`: text*
- `target`: text*
- `variant`: text*
- `quantity`: text*
- `value`: number*
- `low95`: bound or spread of the ratio beside it, no unit*
- `high95`: bound or spread of the ratio beside it, no unit*
- `threshold`: text*
- `answer`: text*
- `how_computed`: text*

### `comparisons/overview_by_setting_query_kind_rule_fit.csv` (41 rows)

- `setting`: text*
- `query_kind`: text*
- `queries_to_targets`: text*
- `rule`: text*
- `fit`: text*
- `run`: text*
- `entry`: text*
- `n_queries`: count*
- `found_over_expected_at_E_le_10`: ratio or share, no unit*
- `low95_at_E_le_10`: E-value (expected count)*
- `high95_at_E_le_10`: E-value (expected count)*
- `found_at_E_le_10`: count*
- `found_over_expected_at_E_le_1`: ratio or share, no unit*
- `low95_at_E_le_1`: E-value (expected count)*
- `high95_at_E_le_1`: E-value (expected count)*
- `found_at_E_le_1`: count*
- `length_standardised_at_E_le_10`: E-value (expected count)*
- `length_standardised_at_E_le_1`: E-value (expected count)*
- `lowest_over_seed_draws_at_E_le_10`: ratio or share, no unit*
- `highest_over_seed_draws_at_E_le_10`: ratio or share, no unit*
- `seed_draws_at_E_le_10`: E-value (expected count)*
- `lowest_over_seed_draws_at_E_le_1`: ratio or share, no unit*
- `highest_over_seed_draws_at_E_le_1`: ratio or share, no unit*
- `model_step_factor`: ratio or share, no unit*
- `share_of_step_factor_at_E_le_10`: ratio or share, no unit*
- `share_of_step_factor_at_E_le_1`: ratio or share, no unit*

### `comparisons/run_against_base.csv` (200 rows)

- `run`: text*
- `setting`: text*
- `queries`: text*
- `target`: text*
- `variant`: text*
- `cutoff`: E-value (expected count)*
- `found_base`: count*
- `found_run`: count*
- `change_percent`: percent*
- `found_over_expected_base`: ratio or share, no unit*
- `found_over_expected_run`: ratio or share, no unit*

## Folder `experiment-critic/`

Cut pieces against whole proteins; K and r_database under other calibration draws; found over expected rescored under those draws (COMPUTED from measured rows and the measured refit constants).

### `experiment-critic/cut_pieces_against_whole_proteins.csv` (16 rows)

- `queries_are`: text*
- `queries`: count*
- `resampled_units`: count*
- `unit`: text*
- `cutoff`: E-value (expected count)*
- `expected_pairs`: count*
- `found_pairs`: count*
- `found_over_expected`: ratio or share, no unit*
- `poisson95_low`: bound or spread of the ratio beside it, no unit*
- `poisson95_high`: bound or spread of the ratio beside it, no unit*
- `resampling95_low`: bound or spread of the ratio beside it, no unit*
- `resampling95_high`: bound or spread of the ratio beside it, no unit*

### `experiment-critic/fit_by_calibration_draw.csv` (15 rows)

- `alphabet`: text*
- `target`: text*
- `refit`: text*
- `n_queries`: count*
- `n_reference_queries`: count*
- `query_residues`: residues*
- `K`: K, no unit*
- `r_database`: r_database, no unit*
- `fit_from_x`: nats*
- `fit_to_x`: nats*
- `x_where_seed1_E_is_10_median_query`: E-value (expected count)*
- `E_of_this_refit_over_E_of_seed1_there_cut_10`: ratio or share, no unit*
- `x_where_seed1_E_is_0.1_median_query`: E-value (expected count)*
- `E_of_this_refit_over_E_of_seed1_there_cut_0.1`: ratio or share, no unit*
- `x_where_seed1_E_is_0.001_median_query`: E-value (expected count)*
- `E_of_this_refit_over_E_of_seed1_there_cut_0.001`: ratio or share, no unit*

### `experiment-critic/found_over_expected_by_query_length.csv` (64 rows)

- `search`: text*
- `same_species`: text*
- `query_length_from`: residues*
- `query_length_below`: residues*
- `queries_in_bin`: count*
- `cutoff`: E-value (expected count)*
- `expected_pairs`: count*
- `found_pairs`: count*
- `found_over_expected`: ratio or share, no unit*
- `poisson_sd_of_ratio`: ratio or share, no unit*

### `experiment-critic/found_over_expected_under_other_draws.csv` (87 rows)

- `search`: text*
- `queries`: count*
- `refit`: text*
- `K`: K, no unit*
- `r_database`: r_database, no unit*
- `cutoff`: E-value (expected count)*
- `expected_pairs`: count*
- `found_pairs`: count*
- `found_over_expected`: ratio or share, no unit*
- `highest_original_E_among_them`: E-value (expected count)*
- `count_may_be_cut_by_max_evalue_100`: text*
- `check_max_abs_log_error_of_recomputed_seed1_E`: number*

### `fitted_constants_per_index.csv` (18 rows)

Parsed on 26 Dec 2026 from the line 'fitted now' of each of the 18 index logs. MEASURED (printed by kmerseek, rounded as printed: a K of 0.0000 is below 0.00005), except the two closed-form columns (COMPUTED by kmerseek from a formula).

- `alphabet`: kmerseek alphabet (text)
- `k`: k-mer size (residues)
- `database`: as above (text)
- `index_name`: default | pairrule | regionscaled | shuffledfit (text)
- `rule`: rule for the chance match rate stored in the index (text)
- `null`: sequences the line was fitted to: database, or shuffled-dipeptide (text)
- `seed`: random seed of the calibration draw (always 1 here; other draws are in xC/calibrations.csv)
- `calibration_proteins`: database proteins searched for the fit (count)
- `regions_in_fit`: regions those searches found (count)
- `K`: fitted K (no unit)
- `r_database`: fitted r_database (no unit; per nat of lambda x S; 1 means the closed form holds)
- `fit_x_low_nats`: lower end of the fitted range of x (nats)
- `fit_x_high_nats`: upper end of the fitted range of x (nats)
- `relatives_from_x_nats`: x from which kmerseek says relatives lift the counts (nats; empty if the log has no such words)
- `rms_of_fit`: root mean square distance of the log counts from the line (natural-log units)
- `database_chance_match_rate`: chance that two database residues fall in the same class (probability)
- `closed_form_K_computed`: COMPUTED by kmerseek: closed-form K at that rate (no unit)
- `closed_form_lambda_nats_per_score_point_computed`: COMPUTED by kmerseek: the number its log prints as 'closed form' (nats per score point)
- `log_file`: the log it was read from (text)

### `found_over_expected_all_runs.csv` (1304 rows)

Made on 26 Dec 2026 from all 67 search files by `quick_table.py`; this is the table to draw from. One row per search file x cutoff x query-length group. MEASURED, except `pairs_expected` and `found_over_expected` (COMPUTED from measured counts). A group with no query has no row.

- `run`: name of the kind of search (text; see xC/kinds_of_search.csv). A name ending in 093 was searched with `--ka-k 0.93`
- `stem`: search file name without .parquet: run.alphabet.queries.database (text)
- `alphabet`: kmerseek alphabet (text)
- `k`: k-mer size (residues)
- `query_kind`: shuffled (dipeptide shuffle) | random (residues drawn from the proteome's frequencies) | permuted (plain shuffle) | reversed real | real | shuffled, cut into N-residue pieces (text)
- `query_species`: ecoli or yeast: the proteome the queries were made from (text)
- `query_subset`: every protein, or every 8th, 16th or 32nd protein in file order (text)
- `database`: E. coli | yeast | random, E. coli composition | random, yeast composition (text)
- `rule`: rule for the chance match rate, read from the search output column pr_same_from: region-length-scaled (default) | pair | region-scaled (text)
- `fit`: default fit (K and r_database fitted on 200 database proteins against the database itself; for a random database, on that database) | fit on shuffled sequences (`--ka-null shuffled-dipeptide`) | closed form K 0.93 (`--ka-k 0.93`, r_database 1) (text)
- `min_shared_kmers`: k-mers a pair must share to be reported (count; 2 is the default, 1 for run mink1)
- `max_evalue_kept`: the `--max-evalue` of the search (E-value; pair counts are complete at every cutoff at or below it)
- `cutoff`: E-value cutoff c (expected number of chance regions; 100, 10, 1 or 0.1)
- `query_length_group`: all | under 150 | 150-299 | 300-499 | 500+ (residues of the query)
- `n_queries`: queries searched in the group, also those with no hit (count). This is the denominator
- `pairs_found`: query-target pairs whose lowest region E-value is at or below the cutoff (count). For shuffled queries against their own species, pairs with the query's own original or its same-sequence copy are left out
- `pairs_expected`: COMPUTED: cutoff x n_queries (count)
- `found_over_expected`: COMPUTED: pairs_found / pairs_expected (ratio; 1 means the E-values are right, above 1 means they are too low)
- `pairs_left_out_note`: what quick_table.py left out, in its own words (text)

## Folder `homolog-labels/`

Real yeast queries against E. coli, split by annotation labels from UniProt cross-references of 25 Dec 2026 (no SCOPe). MEASURED counts; `expected_*` columns are COMPUTED.

### `homolog-labels/all_runs_by_cutoff.tsv` (55 rows)

- `search`: text*
- `kmerseek_setting`: text*
- `rule`: text*
- `K`: K, no unit*
- `r_database`: r_database, no unit*
- `queries`: text*
- `target`: text*
- `evalue_cutoff`: E-value (expected count)*
- `n_queries`: count*
- `pairs_found`: count*
- `strict_found`: count*
- `loose_only_found`: count*
- `not_annotated_found`: count*
- `strict_narrow_found`: count*
- `structure_only_found`: count*
- `site_only_found`: count*
- `with_an_unannotated_protein`: count*
- `found_not_loose`: count*
- `expected_not_loose`: count*
- `found_over_expected_not_loose`: ratio or share, no unit*
- `found_over_expected_not_loose_products`: ratio or share, no unit*
- `found_not_loose_without_structure`: count*
- `expected_not_loose_without_structure`: count*
- `found_over_expected_not_loose_without_structure`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_products`: ratio or share, no unit*
- `found_not_strict`: count*
- `expected_not_strict`: count*
- `found_over_expected_not_strict`: ratio or share, no unit*
- `found_over_expected_not_strict_products`: ratio or share, no unit*
- `strict_pairs_for_these_queries`: count*
- `loose_pairs_for_these_queries`: count*
- `share_of_strict_pairs_found`: ratio or share, no unit*
- `share_of_loose_pairs_found`: ratio or share, no unit*
- `all_found_over_cutoff_times_queries`: ratio or share, no unit*
- `found_over_expected_not_loose_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_high95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_high95`: ratio or share, no unit*
- `found_over_expected_not_strict_low95`: ratio or share, no unit*
- `found_over_expected_not_strict_high95`: ratio or share, no unit*
- `run`: text*
- `alphabet`: text*
- `pr_same_from`: text*
- `fit_source`: text*
- `found_not_loose_both_transmembrane`: count*
- `expected_not_loose_both_transmembrane`: count*
- `found_over_expected_not_loose_both_transmembrane`: ratio or share, no unit*
- `found_not_loose_other`: count*
- `expected_not_loose_other`: count*
- `found_over_expected_not_loose_other`: ratio or share, no unit*
- `queries_with_a_transmembrane_segment`: count*
- `share_of_database_residues_in_transmembrane_proteins`: ratio or share, no unit*
- `not_annotated_region_mostly_in_transmembrane_segments_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_one`: count*
- `not_annotated_region_in_neither`: count*

### `homolog-labels/real.hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv` (11 rows)

- `search`: text*
- `kmerseek_setting`: text*
- `rule`: text*
- `K`: K, no unit*
- `r_database`: r_database, no unit*
- `queries`: text*
- `target`: text*
- `evalue_cutoff`: E-value (expected count)*
- `n_queries`: count*
- `pairs_found`: count*
- `strict_found`: count*
- `loose_only_found`: count*
- `not_annotated_found`: count*
- `strict_narrow_found`: count*
- `structure_only_found`: count*
- `site_only_found`: count*
- `with_an_unannotated_protein`: count*
- `found_not_loose`: count*
- `expected_not_loose`: count*
- `found_over_expected_not_loose`: ratio or share, no unit*
- `found_over_expected_not_loose_products`: ratio or share, no unit*
- `found_not_loose_without_structure`: count*
- `expected_not_loose_without_structure`: count*
- `found_over_expected_not_loose_without_structure`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_products`: ratio or share, no unit*
- `found_not_strict`: count*
- `expected_not_strict`: count*
- `found_over_expected_not_strict`: ratio or share, no unit*
- `found_over_expected_not_strict_products`: ratio or share, no unit*
- `strict_pairs_for_these_queries`: count*
- `loose_pairs_for_these_queries`: count*
- `share_of_strict_pairs_found`: ratio or share, no unit*
- `share_of_loose_pairs_found`: ratio or share, no unit*
- `all_found_over_cutoff_times_queries`: ratio or share, no unit*
- `found_over_expected_not_loose_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_high95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_high95`: ratio or share, no unit*
- `found_over_expected_not_strict_low95`: ratio or share, no unit*
- `found_over_expected_not_strict_high95`: ratio or share, no unit*
- `run`: text*
- `alphabet`: text*
- `pr_same_from`: text*
- `fit_source`: text*
- `found_not_loose_both_transmembrane`: count*
- `expected_not_loose_both_transmembrane`: count*
- `found_over_expected_not_loose_both_transmembrane`: ratio or share, no unit*
- `found_not_loose_other`: count*
- `expected_not_loose_other`: count*
- `found_over_expected_not_loose_other`: ratio or share, no unit*
- `queries_with_a_transmembrane_segment`: count*
- `share_of_database_residues_in_transmembrane_proteins`: ratio or share, no unit*
- `not_annotated_region_mostly_in_transmembrane_segments_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_one`: count*
- `not_annotated_region_in_neither`: count*

### `homolog-labels/real093.protein20.yeast.ecoli.by_cutoff.tsv` (11 rows)

- `search`: text*
- `kmerseek_setting`: text*
- `rule`: text*
- `K`: K, no unit*
- `r_database`: r_database, no unit*
- `queries`: text*
- `target`: text*
- `evalue_cutoff`: E-value (expected count)*
- `n_queries`: count*
- `pairs_found`: count*
- `strict_found`: count*
- `loose_only_found`: count*
- `not_annotated_found`: count*
- `strict_narrow_found`: count*
- `structure_only_found`: count*
- `site_only_found`: count*
- `with_an_unannotated_protein`: count*
- `found_not_loose`: count*
- `expected_not_loose`: count*
- `found_over_expected_not_loose`: ratio or share, no unit*
- `found_over_expected_not_loose_products`: ratio or share, no unit*
- `found_not_loose_without_structure`: count*
- `expected_not_loose_without_structure`: count*
- `found_over_expected_not_loose_without_structure`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_products`: ratio or share, no unit*
- `found_not_strict`: count*
- `expected_not_strict`: count*
- `found_over_expected_not_strict`: ratio or share, no unit*
- `found_over_expected_not_strict_products`: ratio or share, no unit*
- `strict_pairs_for_these_queries`: count*
- `loose_pairs_for_these_queries`: count*
- `share_of_strict_pairs_found`: ratio or share, no unit*
- `share_of_loose_pairs_found`: ratio or share, no unit*
- `all_found_over_cutoff_times_queries`: ratio or share, no unit*
- `found_over_expected_not_loose_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_high95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_high95`: ratio or share, no unit*
- `found_over_expected_not_strict_low95`: ratio or share, no unit*
- `found_over_expected_not_strict_high95`: ratio or share, no unit*
- `run`: text*
- `alphabet`: text*
- `pr_same_from`: text*
- `fit_source`: text*
- `found_not_loose_both_transmembrane`: count*
- `expected_not_loose_both_transmembrane`: count*
- `found_over_expected_not_loose_both_transmembrane`: ratio or share, no unit*
- `found_not_loose_other`: count*
- `expected_not_loose_other`: count*
- `found_over_expected_not_loose_other`: ratio or share, no unit*
- `queries_with_a_transmembrane_segment`: count*
- `share_of_database_residues_in_transmembrane_proteins`: ratio or share, no unit*
- `not_annotated_region_mostly_in_transmembrane_segments_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_one`: count*
- `not_annotated_region_in_neither`: count*

### `homolog-labels/realpair.hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv` (11 rows)

- `search`: text*
- `kmerseek_setting`: text*
- `rule`: text*
- `K`: K, no unit*
- `r_database`: r_database, no unit*
- `queries`: text*
- `target`: text*
- `evalue_cutoff`: E-value (expected count)*
- `n_queries`: count*
- `pairs_found`: count*
- `strict_found`: count*
- `loose_only_found`: count*
- `not_annotated_found`: count*
- `strict_narrow_found`: count*
- `structure_only_found`: count*
- `site_only_found`: count*
- `with_an_unannotated_protein`: count*
- `found_not_loose`: count*
- `expected_not_loose`: count*
- `found_over_expected_not_loose`: ratio or share, no unit*
- `found_over_expected_not_loose_products`: ratio or share, no unit*
- `found_not_loose_without_structure`: count*
- `expected_not_loose_without_structure`: count*
- `found_over_expected_not_loose_without_structure`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_products`: ratio or share, no unit*
- `found_not_strict`: count*
- `expected_not_strict`: count*
- `found_over_expected_not_strict`: ratio or share, no unit*
- `found_over_expected_not_strict_products`: ratio or share, no unit*
- `strict_pairs_for_these_queries`: count*
- `loose_pairs_for_these_queries`: count*
- `share_of_strict_pairs_found`: ratio or share, no unit*
- `share_of_loose_pairs_found`: ratio or share, no unit*
- `all_found_over_cutoff_times_queries`: ratio or share, no unit*
- `found_over_expected_not_loose_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_high95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_high95`: ratio or share, no unit*
- `found_over_expected_not_strict_low95`: ratio or share, no unit*
- `found_over_expected_not_strict_high95`: ratio or share, no unit*
- `run`: text*
- `alphabet`: text*
- `pr_same_from`: text*
- `fit_source`: text*
- `found_not_loose_both_transmembrane`: count*
- `expected_not_loose_both_transmembrane`: count*
- `found_over_expected_not_loose_both_transmembrane`: ratio or share, no unit*
- `found_not_loose_other`: count*
- `expected_not_loose_other`: count*
- `found_over_expected_not_loose_other`: ratio or share, no unit*
- `queries_with_a_transmembrane_segment`: count*
- `share_of_database_residues_in_transmembrane_proteins`: ratio or share, no unit*
- `not_annotated_region_mostly_in_transmembrane_segments_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_one`: count*
- `not_annotated_region_in_neither`: count*

### `homolog-labels/realpair093.protein20.yeast.ecoli.by_cutoff.tsv` (11 rows)

- `search`: text*
- `kmerseek_setting`: text*
- `rule`: text*
- `K`: K, no unit*
- `r_database`: r_database, no unit*
- `queries`: text*
- `target`: text*
- `evalue_cutoff`: E-value (expected count)*
- `n_queries`: count*
- `pairs_found`: count*
- `strict_found`: count*
- `loose_only_found`: count*
- `not_annotated_found`: count*
- `strict_narrow_found`: count*
- `structure_only_found`: count*
- `site_only_found`: count*
- `with_an_unannotated_protein`: count*
- `found_not_loose`: count*
- `expected_not_loose`: count*
- `found_over_expected_not_loose`: ratio or share, no unit*
- `found_over_expected_not_loose_products`: ratio or share, no unit*
- `found_not_loose_without_structure`: count*
- `expected_not_loose_without_structure`: count*
- `found_over_expected_not_loose_without_structure`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_products`: ratio or share, no unit*
- `found_not_strict`: count*
- `expected_not_strict`: count*
- `found_over_expected_not_strict`: ratio or share, no unit*
- `found_over_expected_not_strict_products`: ratio or share, no unit*
- `strict_pairs_for_these_queries`: count*
- `loose_pairs_for_these_queries`: count*
- `share_of_strict_pairs_found`: ratio or share, no unit*
- `share_of_loose_pairs_found`: ratio or share, no unit*
- `all_found_over_cutoff_times_queries`: ratio or share, no unit*
- `found_over_expected_not_loose_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_high95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_high95`: ratio or share, no unit*
- `found_over_expected_not_strict_low95`: ratio or share, no unit*
- `found_over_expected_not_strict_high95`: ratio or share, no unit*
- `run`: text*
- `alphabet`: text*
- `pr_same_from`: text*
- `fit_source`: text*
- `found_not_loose_both_transmembrane`: count*
- `expected_not_loose_both_transmembrane`: count*
- `found_over_expected_not_loose_both_transmembrane`: ratio or share, no unit*
- `found_not_loose_other`: count*
- `expected_not_loose_other`: count*
- `found_over_expected_not_loose_other`: ratio or share, no unit*
- `queries_with_a_transmembrane_segment`: count*
- `share_of_database_residues_in_transmembrane_proteins`: ratio or share, no unit*
- `not_annotated_region_mostly_in_transmembrane_segments_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_one`: count*
- `not_annotated_region_in_neither`: count*

### `homolog-labels/realscaled.hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv` (11 rows)

- `search`: text*
- `kmerseek_setting`: text*
- `rule`: text*
- `K`: K, no unit*
- `r_database`: r_database, no unit*
- `queries`: text*
- `target`: text*
- `evalue_cutoff`: E-value (expected count)*
- `n_queries`: count*
- `pairs_found`: count*
- `strict_found`: count*
- `loose_only_found`: count*
- `not_annotated_found`: count*
- `strict_narrow_found`: count*
- `structure_only_found`: count*
- `site_only_found`: count*
- `with_an_unannotated_protein`: count*
- `found_not_loose`: count*
- `expected_not_loose`: count*
- `found_over_expected_not_loose`: ratio or share, no unit*
- `found_over_expected_not_loose_products`: ratio or share, no unit*
- `found_not_loose_without_structure`: count*
- `expected_not_loose_without_structure`: count*
- `found_over_expected_not_loose_without_structure`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_products`: ratio or share, no unit*
- `found_not_strict`: count*
- `expected_not_strict`: count*
- `found_over_expected_not_strict`: ratio or share, no unit*
- `found_over_expected_not_strict_products`: ratio or share, no unit*
- `strict_pairs_for_these_queries`: count*
- `loose_pairs_for_these_queries`: count*
- `share_of_strict_pairs_found`: ratio or share, no unit*
- `share_of_loose_pairs_found`: ratio or share, no unit*
- `all_found_over_cutoff_times_queries`: ratio or share, no unit*
- `found_over_expected_not_loose_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_high95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_low95`: ratio or share, no unit*
- `found_over_expected_not_loose_without_structure_high95`: ratio or share, no unit*
- `found_over_expected_not_strict_low95`: ratio or share, no unit*
- `found_over_expected_not_strict_high95`: ratio or share, no unit*
- `run`: text*
- `alphabet`: text*
- `pr_same_from`: text*
- `fit_source`: text*
- `found_not_loose_both_transmembrane`: count*
- `expected_not_loose_both_transmembrane`: count*
- `found_over_expected_not_loose_both_transmembrane`: ratio or share, no unit*
- `found_not_loose_other`: count*
- `expected_not_loose_other`: count*
- `found_over_expected_not_loose_other`: ratio or share, no unit*
- `queries_with_a_transmembrane_segment`: count*
- `share_of_database_residues_in_transmembrane_proteins`: ratio or share, no unit*
- `not_annotated_region_mostly_in_transmembrane_segments_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_both`: count*
- `not_annotated_region_mostly_in_disordered_or_biased_stretch_of_one`: count*
- `not_annotated_region_in_neither`: count*

### `homolog-labels/shuffled_baseline_by_cutoff.tsv` (55 rows)

- `search`: text*
- `shuffled_search`: text*
- `evalue_cutoff`: E-value (expected count)*
- `n_queries`: count*
- `pairs_found`: count*
- `expected`: count*
- `found_over_expected`: ratio or share, no unit*
- `low95`: bound or spread of the ratio beside it, no unit*
- `high95`: bound or spread of the ratio beside it, no unit*
- `pairs_on_strict_labelled_pairs`: count*
- `pairs_on_loose_labelled_pairs`: count*
- `pairs_on_loose_without_structure_labelled_pairs`: count*

## Folder `p3/`

HP found over expected by query length, as printed in the report's table (rounded to 2 places). MEASURED.

### `p3/hp_found_over_expected_by_query_length.tsv` (18 rows)

- `queries`: text*
- `rule_and_fit`: text*
- `n_queries`: count*
- `pooled_E10`: ratio or share, no unit*
- `pooled_E1`: ratio or share, no unit*
- `under_150`: ratio or share, no unit*
- `from_150_to_299`: ratio or share, no unit*
- `from_300_to_499`: ratio or share, no unit*
- `from_500`: ratio or share, no unit*
- `search_output`: text*

## Folder `p3b/`

Query-length table with 95% intervals, and pairs of two membrane proteins against all other pairs, under the three rules. MEASURED counts; `*_expected` columns are COMPUTED (cutoff x queries x share of the search made of such pairs).

### `p3b/found_over_expected_by_query_length.tsv` (280 rows)

- `series`: text*
- `search`: text*
- `query_length_group`: text*
- `queries`: count*
- `evalue_cutoff`: E-value (expected count)*
- `pairs_found`: count*
- `pairs_expected`: count*
- `found_over_expected`: ratio or share, no unit*
- `low95`: bound or spread of the ratio beside it, no unit*
- `high95`: bound or spread of the ratio beside it, no unit*
- `ratio_printed_by_quick_table`: ratio or share, no unit*

### `p3b/membrane_pairs_real_and_reversed.tsv` (18 rows)

- `queries`: text*
- `rule`: text*
- `rule_in_file`: text*
- `evalue_cutoff`: E-value (expected count)*
- `pairs_found`: count*
- `pairs_expected`: count*
- `found_over_expected`: ratio or share, no unit*
- `both_membrane_found`: count*
- `both_membrane_expected`: count*
- `both_membrane_found_over_expected`: ratio or share, no unit*
- `both_membrane_low95`: bound or spread of the ratio beside it, no unit*
- `both_membrane_high95`: bound or spread of the ratio beside it, no unit*
- `other_found`: count*
- `other_expected`: count*
- `other_found_over_expected`: ratio or share, no unit*
- `both_membrane_pairs_with_half_of_region_in_segments_of_both`: count*
- `share_of_those_pairs`: ratio or share, no unit*
- `mean_share_of_region_in_segments_query`: ratio or share, no unit*
- `mean_share_of_region_in_segments_target`: ratio or share, no unit*
- `share_of_residues_in_segments_membrane_queries`: ratio or share, no unit*
- `share_of_residues_in_segments_membrane_targets`: ratio or share, no unit*

## Folder `protein20/`

protein20 pairs by whole raw score. In `kmerseek_files_by_raw_score.tsv` the `in_file_*` columns are MEASURED; `formula_*` and `exact_runs_*` columns are COMPUTED by the report's own code.

### `protein20/kmerseek_files_by_raw_score.tsv` (112 rows)

First line starts with `#`: a comment, skip it when reading.

- `kmerseek_output_file`: text*
- `search`: text*
- `queries`: text*
- `targets`: text*
- `number_of_queries`: count*
- `pairs_left_out`: text*
- `raw_score_at_least`: score points*
- `in_file_pairs_best_raw_score`: score points*
- `in_file_pairs_longest_run`: count*
- `in_file_regions`: count*
- `formula_database_chance_match_rate`: probability*
- `formula_each_pairs_chance_match_rate`: probability*
- `exact_runs_without_mismatch_ends_counted`: count*
- `found_over_formula_database`: ratio or share, no unit*
- `found_over_formula_each_pair`: ratio or share, no unit*
- `regions_over_exact_runs`: ratio or share, no unit*
- `in_file_pairs_E_le_10`: E-value (expected count)*
- `found_over_expected_E_le_10`: ratio or share, no unit*
- `in_file_pairs_E_le_1`: E-value (expected count)*
- `found_over_expected_E_le_1`: ratio or share, no unit*
- `in_file_pairs_E_le_0.1`: E-value (expected count)*
- `found_over_expected_E_le_0.1`: ratio or share, no unit*
- `in_file_pairs_E_le_0.01`: E-value (expected count)*
- `found_over_expected_E_le_0.01`: ratio or share, no unit*
- `in_file_pairs_E_le_0.001`: E-value (expected count)*
- `found_over_expected_E_le_0.001`: ratio or share, no unit*

### `protein20/protein20_pairs_by_raw_score_with_lines.csv` (24 rows)

Made on 26 Dec 2026 for figure S6. `pairs_found_measured` is MEASURED (copied from protein20/kmerseek_files_by_raw_score.tsv, column in_file_pairs_best_raw_score; at raw score 5 and 6 the count is incomplete because the search keeps only pairs with E <= 100 and 2 shared k-mers). Every other number column is COMPUTED.

- `stem`: search file (text)
- `queries`: query file name (text)
- `database`: ecoli or yeast (text)
- `n_queries`: queries (count)
- `raw_score_at_least`: whole raw score S = matches - 2 x mismatches (score points); the row counts pairs whose best region has at least this score
- `pairs_found_measured`: MEASURED: pairs with best raw score at least S (count)
- `closed_form_pairs_in_source_table_computed`: COMPUTED by the report's protein20 agent: sum over queries of 0.93 x m x n x exp(-lambda x S) (count)
- `closed_form_pairs_recomputed`: COMPUTED here: 0.93 x query_residues_total x database_residues_n x exp(-lambda x S) (count; within 2% of the column before, checked)
- `fitted_line_pairs_computed`: COMPUTED here: K_fitted x query_residues_total x database_residues_n x exp(-r_database_fitted x lambda x S) (count). kmerseek itself uses each region's own lambda, so this is the line at the database's lambda, not kmerseek's E-value of any one region
- `K_fitted`: K of the index's default fit, from the search output (no unit)
- `r_database_fitted`: r_database of that fit (no unit)
- `database_chance_match_rate`: probability
- `lambda_database_nats_per_score_point`: lambda solving u e^lambda + (1-u) e^(-2 lambda) = 1 at that rate (nats per score point)
- `query_residues_total`: residues in the query file (residues)
- `database_residues_n`: kmerseek's n, each different sequence once (residues)

## Folder `xC/`

The report's methods tables: every kind of search, every index build and refit with its fitted K and r_database, the query sets, what was dropped.

### `xC/calibrations.csv` (18 rows)

- `setting`: text*
- `database`: text*
- `name`: text*
- `what_changes`: text*
- `flags`: text*
- `state`: text*
- `K`: text*
- `r_database`: r_database, no unit*
- `fitted_over_x`: text*

### `xC/calibrations_compact.csv` (6 rows)

- `setting`: text*
- `database`: text*
- `refits_done`: text*
- `not_finished`: text*
- `dropped`: text*

### `xC/calibrations_dropped.csv` (4 rows)

- `what_changes`: text*
- `flags`: text*
- `dropped_refits`: count*
- `which`: text*

### `xC/index_builds.csv` (20 rows)

- `setting`: text*
- `database`: text*
- `variant`: text*
- `flag_added`: text*
- `state`: text*
- `K`: text*
- `r_database`: r_database, no unit*
- `fitted_over_x`: text*
- `regions_in_fit`: text*
- `wall_minutes`: minutes*

### `xC/kinds_of_search.csv` (15 rows)

- `name`: text*
- `change_and_flags`: text*
- `searches`: text*
- `state`: text*

### `xC/query_sets.csv` (7 rows)

- `file`: text*
- `what_it_holds`: text*
- `how_it_was_made`: text*
- `random_seed`: text*
- `ecoli_sequences`: text*
- `yeast_sequences`: text*

### `xC/state_summary.csv` (4 rows)

- `kind_of_job`: text*
- `jobs`: number*
- `done`: number*
- `dropped`: count*
- `not_finished`: number*
- `files_read_at`: text*

### `xC/wall_times.csv` (4 rows)

- `kind_of_job`: text*
- `HP`: text*
- `gbmr4`: text*
- `protein20`: text*
- `all_jobs_together_hours`: number*
