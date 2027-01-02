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
