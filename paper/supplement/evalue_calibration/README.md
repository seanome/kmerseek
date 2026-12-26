# E-value calibration across protein alphabets

[The legends](legends.md) give the counts behind S1–S7. Each search counts a query and target once, at their lowest region E-value.
A ratio of 1 means the search found as many pairs as expected.

## Redraw offline

Run this from the root of the kmerseek checkout with Python 3, matplotlib, pandas and NumPy.

```sh
make -C paper/supplement/evalue_calibration
```

The Makefile reads the committed tables and uses the repository’s publication style.
It needs no sequence files, network access or kmerseek executable.
The scripts use Fraunces for headings, Source Sans 3 for text and the bundled Fantasque Sans Mono for alphabet names.
If a font is unavailable, the corresponding fallback is DejaVu Serif, DejaVu Sans or DejaVu Sans Mono.
The PDFs embed TrueType fonts. The PNGs use 300 dots per inch.

## Measurements

The 32 original files came from `evalue_tables_2026-12-25.zip`.
See [the original table guide](tables/README.md) for the source columns and units.
The original searches used kmerseek 0.6.1 at `3eb942c`.

[Part B](tables/part_b_status.md) lists measurements, dates, commits, missing fits and query preparation.
The additional searches use the same k-mer size for the two searches within each alphabet.
For alphabets with two or three classes, k is 15. Other new alphabets use the index default of 10.

The scripts under `scripts/part_b` keep FASTA files and indexes outside this folder.
`make_queries.py` reads UniProt proteomes UP000000625 and UP000002311 as ecoli.fasta and yeast.fasta in the working directory.
It checks all lengths and dipeptide counts after shuffling.
`run.sbatch` records the Sherlock environment, binary paths, build and serial search commands.
It expects the scripts, prepared inputs, alphabets.csv and the automatic calibration checkout in the submission directory.
Each command has one hour and the allocation has 12 hours.
`found_over_expected.py` counts pairs and includes queries with no matches.
`collect.py` takes the results directory and measurement date from the job log and writes the Part B tables.

Two further branches appeared while the initial job ran. The same batch script with the argument `later` builds the area and filter worktrees in sequence after the first job.
Each branch now uses its own Cargo target directory. The script checks the requested flag in the compiled index help before starting a search.
Collect the count files, index logs and search logs together. The collector checks that each search with computed constants read the same values from the index. Use the filter retry logs in place of the failed attempt. [The branch list](tables/new_calibrations.csv) pins the three commits.

## Input checksums

The UniProt stream endpoint returned 4,403 E. coli and 6,067 yeast records, in download order.
The seed alone does not identify the queries. These SHA-256 checksums identify the archive and inputs.

```text
e1bbda44a43002e590e421793905fef6dccd8dea3524c0153a15e73c6fc615cb  evalue_tables_2026-12-25.zip
c67bb322c2d9c963b7e6d6fc260e8a59048a9de56ad67c9a856a4357dba29035  ecoli.fasta
ff67ac6e6c9192838c1705199ccd9e9c751f372e22264846e9a39e8756e7a105  yeast.fasta
62c5f857d53328b233366d835ce6adb2243c81f053b4386962aa5085bac760db  ecoli_random.fasta
fc7d7a7f00a4085fa8a9adcfb6e8204262be92f8f2355e3702dd23a3259d6e6c  ecoli_random.sub8.fasta
8c0b1389b4ada0faa88daa6660046873b9ba047b0f197ea0e4304f3ce13ecdef  yeast_shuffled.sub8.fasta
```

## Reading the controls

The [random-control table](tables/part_b_status.md#random-controls-at-all-four-cutoffs) gives the largest ratio by query length alongside each pooled series.
For gbmr4, the score-length adjustment gives 0.94, 0.95, 0.96 and 0.96 across cutoffs 100, 10, 1 and 0.1.
The same adjustment gives HP a pooled 0.98 at cutoff 10.
At cutoff 0.1 it gives 158 pairs for 119 short queries, compared with 11.9 expected.
That ratio of 13.28 exceeds the 1.25 limit.

The December 25 gbmr4 searches used different query subsets from December 26.
A comparison across dates cannot isolate a calibration change.
The new searches test one pair of proteomes. They do not establish a general default.

## Automatic protein20 calibration

The automatic method uses the closed form when the fitted range spans fewer than four raw scores and the formula is available.
A valid index can therefore report either `fitted now` or `computed now`.
The `auto-protein20` argument to `scripts/part_b/run.sbatch` repeats the shuffled yeast search and the random E. coli control at k = 5.
Each search reads the constants stored in its own index. [The constants table](tables/part_b_status.md#constants-chosen-by-the-automatic-method) records the choice for each database.

Sherlock job 57130858 used K = 0.9282 for E. coli and K = 0.9288 for the random database. Both indexes used r = 1.
At E ≤ 10 the shuffled yeast queries gave 1,788 pairs against 7,590 expected (0.236).
The random E. coli queries gave 1,102 against 5,510 expected (0.200).

## Why the gbmr7 counts differ

[Eight searches with both sets of fitted constants](gbmr7.md) reproduced PR 194 and PR 195 at all four cutoffs. On identical PR 194 inputs, switching only the constants raised the number of pairs at E ≤ 10 from 1 to 5,153 against 5,510 expected.

## When does the fit stop too early?

[The stopping-rule study](stopping.md) covers all 24 alphabets. The current fit stopped early in 30 of 480 testable random calibrations. Requiring additional evidence before discarding a full window of eight bins improved 12 of 13 affected searches at E ≤ 10. Three of those searches were fresh tests after the rule was chosen. Run `make stopping` to rebuild the comparison without new searches.
