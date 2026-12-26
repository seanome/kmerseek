# Do shuffled queries find too few chance pairs because of the sequences the E-values are fitted on?

In the [E. coli and yeast searches](one-database-size.md#e-coli-and-yeast-proteomes), shuffled
queries found about half the pairs expected, also without chaining: 168,074 pairs at an E-value of
10 or less, where 313,200 were expected. A shuffled query has no relatives, so every pair it finds
is a chance match, and right E-values would give the expected number if every pair were reported.

Not every pair is. Every search here, under both fits, used the default `--min-shared-kmers 2`, so a
pair that shares only one k-mer is never reported, whatever its E-value. The expected number counts
all pairs. In a smaller test under protein20 k5 without chaining, 25 BCL-2-like proteins against 500
shuffles of them, this minimum took the pairs at an E-value of 10 or less from 320 to 94, where 228.6
were expected ([PR 184](https://github.com/seanome/kmerseek/pull/184), `docs/release-0.6.1/image.md`).
So part of protein20's shortfall below may come from the minimum and not from the fit. How large the
effect is on these proteomes was not measured.

## The idea

`kmerseek index` fits the two E-value constants, K and r_database, on the database's real sequences
(`--ka-null database`, the default). On Swiss-Prot, [such a fit gives larger E-values than one on
shuffled sequences](../evalue.md#why-the-e-values-are-fitted-on-real-sequences): 1,310 against 660
at a region score of 15, for a 200-residue query. That was measured under another alphabet,
hp_thomas_dill2 k12, and the gap grows with the score (2.7 times at a score of 20). The queries here are shuffled so that each protein
keeps its counts of neighbouring residue pairs. `--ka-null shuffled-dipeptide` shuffles the same way,
but takes 200 proteins of the database, not the queries. So the default may find too few pairs by
design.

## The test

The same shuffled queries were searched against the same proteomes without chaining, on indexes
fitted with `--ka-null shuffled-dipeptide`. This does not propose changing the default.

The prediction was fixed before the run: with the three alphabets and the four target lengths added
together, at E = 10, found / expected is between 0.8 and 1.25 if the choice of fit explains the
shortfall. The limits rest on the Swiss-Prot figure above, not on these proteomes: E-values about 2
times smaller would bring 0.54 to about 1.

## The result

**Not explained: with the shuffled fit the queries find 541,189 pairs, 1.73 times the number
expected.**

Most of those pairs, 460,291, come from gbmr4 and protein20, where the shuffled fits are poor and
kmerseek warns about them (see [The fits](#the-fits)). hp_lehninger2 is the only alphabet whose
shuffled fits have no warning. There the shuffled fit moves found / expected from 0.66 to 0.77, about
a third of the way to 1. It moves no further because the two fits are close: for a query of average
length, near E = 10, the shuffled fit gives E-values 1.27 times smaller for E. coli and 1.09 times
smaller for yeast.

![Chance pairs by the sequences the E-values are fitted on](../images/chance_pairs_by_fit_ecoli_yeast.png)

E-value of 10 or less, no chaining, both shuffled searches and all target lengths added together. The
limits were set for the three alphabets together, so the grey box is on that row only.

The three alphabets added together:

| Cutoff | Target length | Expected | Found, default fit | Found, shuffled fit | Default / expected | Shuffled / expected |
|---|---|---|---|---|---|---|
| E = 10 | 1-200 | 30,938 | 13,629 | 42,673 | 0.44 | 1.38 |
| E = 10 | 201-400 | 93,777 | 50,642 | 143,199 | 0.54 | 1.53 |
| E = 10 | 401-800 | 120,920 | 66,089 | 213,279 | 0.55 | 1.76 |
| E = 10 | 801+ | 67,565 | 37,714 | 142,038 | 0.56 | 2.10 |
| E = 10 | all | 313,200 | 168,074 | 541,189 | 0.54 | 1.73 |
| E = 1 | 1-200 | 3,094 | 942 | 27,917 | 0.30 | 9.02 |
| E = 1 | 201-400 | 9,378 | 3,802 | 89,042 | 0.41 | 9.50 |
| E = 1 | 401-800 | 12,092 | 4,881 | 124,134 | 0.40 | 10.27 |
| E = 1 | 801+ | 6,756 | 2,984 | 76,745 | 0.44 | 11.36 |
| E = 1 | all | 31,320 | 12,609 | 317,838 | 0.40 | 10.15 |

The combined number adds up unlike results. By alphabet, at E = 10 and all target lengths:

| Alphabet | Expected | Found, default fit | Found, shuffled fit | Default / expected | Shuffled / expected |
|---|---|---|---|---|---|
| hp_lehninger2 k15 | 104,400 | 68,670 | 80,898 | 0.66 | 0.77 |
| gbmr4 k10 | 104,400 | 72,751 | 161,614 | 0.70 | 1.55 |
| protein20 k5 | 104,400 | 26,653 | 298,677 | 0.26 | 2.86 |

The shuffled fit brings hp_lehninger2 closer to the expected number, but not inside the limits. It
takes gbmr4 and protein20 from too few pairs to too many, with both searches added together.

By search, at E = 10 and all target lengths:

| Alphabet | Search | Expected | Found, default fit | Found, shuffled fit | Default / expected | Shuffled / expected |
|---|---|---|---|---|---|---|
| hp_lehninger2 k15 | shuffled E. coli against yeast | 43,910 | 29,507 | 32,244 | 0.67 | 0.73 |
| hp_lehninger2 k15 | shuffled yeast against E. coli | 60,490 | 39,163 | 48,654 | 0.65 | 0.80 |
| gbmr4 k10 | shuffled E. coli against yeast | 43,910 | 27,043 | 134,402 | 0.62 | 3.06 |
| gbmr4 k10 | shuffled yeast against E. coli | 60,490 | 45,708 | 27,212 | 0.76 | 0.45 |
| protein20 k5 | shuffled E. coli against yeast | 43,910 | 8,949 | 149,915 | 0.20 | 3.41 |
| protein20 k5 | shuffled yeast against E. coli | 60,490 | 17,704 | 148,762 | 0.29 | 2.46 |

Under gbmr4 the two searches move apart: far too many pairs on yeast targets, and fewer than with
the default fit on E. coli targets.

## The fits

| Alphabet | Database | K, default | K, shuffled | r_database, default | r_database, shuffled |
|---|---|---|---|---|---|
| hp_lehninger2 k15 | E. coli | 0.0085 | 0.0177 | 0.910 | 0.977 |
| hp_lehninger2 k15 | yeast | 0.0135 | 0.0084 | 0.947 | 0.921 |
| gbmr4 k10 | E. coli | 0.0148 | 0.0041 | 0.790 | 0.688 |
| gbmr4 k10 | yeast | 0.0103 | 0.0166 | 0.762 | 0.888 |
| protein20 k5 | E. coli | 0.0000 | 45048491.4144 | 0.370 | 2.415 |
| protein20 k5 | yeast | 0.0019 | 615886950.1007 | 0.642 | 2.575 |

The logs print K to 4 decimals. The 0.0000 is a K below 0.00005, not zero.

A fit is a line through counts of regions in score bins half a unit wide. kmerseek uses 8 bins when
it can, and accepts no fewer than 4. Both hp_lehninger2 shuffled fits have 8. All four shuffled fits
of gbmr4 and protein20 have 4, and the index and search logs warn about each: "the fit has only 4
bins".

Under gbmr4 the shuffled fits stop at scores of 9 (E. coli) and 8.5 (yeast), but for a query of
average length an E-value of 10 falls near a score of 18 and 16. The line is used far beyond the
scores it was fitted on, so a small error in its slope changes the E-value a lot. The two slopes miss
in opposite directions: 0.688 for E. coli and 0.888 for yeast, where shuffled sequences give 0.819
and 0.769 over the higher scores of the default fit. This fits with the two searches moving apart.

K should be [well under 1](../evalue.md). Under protein20 the shuffled K is 45 million for E. coli
and 616 million for yeast, and 292,121 of the
298,677 pairs found at E = 10 are also at or below E = 1, where 10,440 are expected. The points lie
further from the fitted line than those of the other two alphabets (rms 1.121 and 0.973, against
0.157 or less). The fitted slopes, 2.415 and 2.575, are 3 to 5 times those of shuffled sequences over
the scores of the default fit, 0.507 and 0.855. The default protein20 fit is poor too (rms 0.925 and 0.644).

Every pair counted here, under both fits, has an E-value computed from K and r_database
(`region_evalue_source` is `ka` in all 12 search CSVs, [counted
here](null_check_57033278_evalue_source.txt)).

So this run does not show what a good fit on shuffled sequences would give for gbmr4 and protein20.
Each query was shuffled once, with one seed, and each fit used one sample of 200 proteins. How much
the results change with another seed was not measured.

## Where it ran

Sherlock job 57033278, `scripts/null_check_proteomes.sbatch` at commit cabafc2: 3 tasks, 1 min 13 s to
34 min 36 s, peak memory 5.2 GiB. The searches used the build of job 56941517, commit 3eb942c. Every
index log says the shuffled fit was stored, and every search log says it was used. The default
searches are those of job 56941518. Counted by
`scripts/score_null_check.py` at commit c64da3d in job 57035018.

Tables: [pairs found and expected](null_check_57033278_counts.tsv),
[by search](null_check_57033278_by_search.tsv),
[K and r_database](null_check_57033278_fits.tsv), [the line each search
log prints for its fit](null_check_57033278_fit_lines.txt), copied from the logs with `awk`. The figure is drawn by `scripts/plot_null_check.py`. The
search CSVs and logs are only on Sherlock, in
`/scratch/users/olgabot/kmerseek-one-database-size/null_check`.
