# What one database size changes in chained E-values

With `--chain-max-gap`, kmerseek joins matched regions that follow each other on both proteins
into one row, a chain. An E-value grows with the size of the database. A single region's used all
the residues in the database, n. A chain's used the number of targets times the target's own
length n_t. Now both use n: a chain's E-value is P × n / n_t, where P is the chance of its summed
score in one pair, and it was P × number of targets.
[How P is worked out](../evalue.md#chaining---chain-max-gap---chain-max-shift).

## 25 BCL-2-like proteins and 500 shuffles

Sherlock job 56940040 (9 minutes, peak memory 15.1 GB), `scripts/chain_evalue_check.sbatch`. It
compared the build before the change (commit 4d0e487, PR 185) with this one (commit 81f6d2c).
Queries: the 25 proteins. Targets: those 25 and 20 shuffles of each, 195,048 residues in 525
targets. Settings: hp_lehninger2 k15, gbmr4 k10 and protein20 k5, every pair written. The gbmr4
index's fit is K = 0.0188162355 with r_database = 0.8143960157; the unit test on BCL2L13 and BAX
uses it. Both were worked back from the E-values in the search CSV, which they reproduce to
within 1e-14.

| All three alphabets and both chaining settings | Before | Now |
|---|---|---|
| Chains | 519 | 509 (19 lost, 9 new) |
| Chains weaker than their best region alone | 19 | 0 |
| Pairs whose lowest E-value chaining raised | 0 | 0 |

A chain made at both chaining settings counts twice. Of the 500 chains in both builds, 447 have a
higher E-value and 53 a lower one, 0.33 to 2.21 times the old. Without chaining the two builds wrote the same files.

Pairs with a lowest E-value of 10 or less:

| Chaining | Alphabet | Real pairs, before to now | Shuffle pairs, before to now |
|---|---|---|---|
| gap 30, shift 10 | hp_lehninger2 k15 | 31 to 31 | 229 to 228 |
| gap 30, shift 10 | gbmr4 k10 | 58 to 56 | 234 to 234 |
| gap 30, shift 10 | protein20 k5 | 24 to 24 | 174 to 175 |
| gap 100, shift 50 | hp_lehninger2 k15 | 31 to 31 | 234 to 230 |
| gap 100, shift 50 | gbmr4 k10 | 60 to 56 | 243 to 240 |
| gap 100, shift 50 | protein20 k5 | 24 to 24 | 191 to 193 |

Four real pairs go above 10, all under gbmr4. Three of them were at or below 10 in 0.6.1 too. No
real pair crosses 1 or 0.001.

| Query | Target | Chaining | Unchained | 0.6.1 | Before | Now |
|---|---|---|---|---|---|---|
| MCL1 | BCL2A1 | both | 24.3 | 7.45 | 6.74 | 14.3 |
| BCL2L13 | BAX | both | 16.3 | 10.5 | 9.49 | 16.3 (not chained) |
| BCL2L10 | BCL-w (BCL2L2) | gap 100 | 19.8 | 9.82 | 8.86 | 17.1 |
| BCL-w (BCL2L2) | BCL2L10 | gap 100 | 18.8 | 9.82 | 8.86 | 16.1 |

Shuffle pairs cross E = 1 in both directions, all through chains. Three go above it: ASPP2 against
a shuffle of BAD (0.68 to 1.51, hp_lehninger2, both chaining settings), and SEC20 and BNIP2 against
shuffles of themselves (protein20, gap 100). Two go below it under protein20 at gap 100, both on shuffles of
the long protein ASPP2: from BAX (2.64 to 0.87) and from BCL2A1 (1.88 to 0.62).

Tables: [every chain](check_56940040_chains.tsv), [every pair that changed](check_56940040_pairs.tsv),
[counts](check_56940040_summary.tsv), [commits](check_56940040_commits.txt).

## E. coli and yeast proteomes

Three searches, each at three kmerseek settings (hp_lehninger2 k15, gbmr4 k10 and protein20 k5):
shuffled E. coli against yeast, shuffled yeast against E. coli, and real E. coli against yeast.
E. coli has 4,391 proteins (1,354,179 residues) and yeast 6,049 (2,936,363 residues). Every protein
was a query, and each was shuffled once, keeping its counts of neighbouring residue pairs. A
shuffled query has no relatives, so every pair it finds is a chance match. A pair counts at E = 10
when its lowest E-value is 10 or less. If E-values were right, each shuffled query would find 10
such pairs, spread over the targets by their residues.

| Sherlock job | What it did | Run time | Peak memory |
|---|---|---|---|
| 56941517 | build both versions | 7 min 42 s | 14.6 GiB |
| 56941518, 7 tasks | search, `scripts/chain_evalue_proteomes.sbatch` | 4 min 9 s to 1 h 35 min 20 s | 3.0 GiB |
| 57032355 | count, `scripts/score_proteome_chains.py` | 26 s | 9.0 GiB |

Before is commit 4d0e487 (PR 185), now is commit 3eb942c. Later commits on this branch change only
comments in `src/rust/`. Without chaining the two builds wrote the same files. No pair with an
E-value of 10 or less without chaining got a higher one with it; the searches write nothing above 10.

![Chance pairs by target length](../images/chance_pairs_by_target_length_ecoli_yeast.png)

Gap 100, shift 50, E-value of 10 or less, the three kmerseek settings and both shuffled searches
added together. **a**, chance pairs found over the number expected; 1 is right. **b**, where the
pairs that chaining added fall, by target length; on the grey band is right.

### All chance pairs

This is the test that was set before the run.

| Chaining | Target length | Expected | Unchained | Before | Now | Before / expected | Now / expected | Now is closer |
|---|---|---|---|---|---|---|---|---|
| gap 30, shift 10 | 1-200 | 30,938 | 13,629 | 14,027 | 13,794 | 0.453 | 0.446 | no |
| gap 30, shift 10 | 201-400 | 93,777 | 50,642 | 51,150 | 51,070 | 0.545 | 0.545 | no |
| gap 30, shift 10 | 401-800 | 120,920 | 66,089 | 66,371 | 66,450 | 0.549 | 0.550 | yes |
| gap 30, shift 10 | 801+ | 67,565 | 37,714 | 37,735 | 37,792 | 0.559 | 0.559 | yes |
| gap 100, shift 50 | 1-200 | 30,938 | 13,629 | 16,101 | 14,880 | 0.520 | 0.481 | no |
| gap 100, shift 50 | 201-400 | 93,777 | 50,642 | 55,650 | 54,996 | 0.593 | 0.586 | no |
| gap 100, shift 50 | 401-800 | 120,920 | 66,089 | 68,853 | 69,913 | 0.569 | 0.578 | yes |
| gap 100, shift 50 | 801+ | 67,565 | 37,714 | 37,956 | 38,619 | 0.562 | 0.572 | yes |

With the three kmerseek settings added together, both builds find about half the chance pairs
expected at every target length, with or without chaining. By alphabet, the new build at gap 100
finds 0.61 to 0.72 of them under gbmr4, 0.49 to 0.75 under hp_lehninger2 and 0.27 to 0.38 under
protein20. All are below 1, so the build that finds more pairs is always the closer one.
[Fitting the E-values on shuffled sequences](shuffled-queries-and-the-fit.md) does not explain the
shortfall: it gives 1.73 times the expected pairs, mostly from gbmr4 and protein20, whose shuffled fits
are poor. Under hp_lehninger2 it closes about a third of the gap.

Rule 1: the test set before the run fails, because the new build is closer to the expected number
for targets of 801 residues or more but not for targets of 1 to 200.

### Chance pairs that chaining added

The second comparison was chosen after seeing the 100-query pilot, so it does not replace the first.
The pilot was the same searches with 100 queries from each proteome (`N_QUERIES=100`, Sherlock job
56940035).

| Chaining | Target length | Expected share | Added before | Added now | Share before | Share now |
|---|---|---|---|---|---|---|
| gap 30, shift 10 | 1-200 | 9.9% | 398 | 165 | 32.9% | 16.0% |
| gap 30, shift 10 | 201-400 | 29.9% | 508 | 428 | 42.0% | 41.5% |
| gap 30, shift 10 | 401-800 | 38.6% | 282 | 361 | 23.3% | 35.0% |
| gap 30, shift 10 | 801+ | 21.6% | 21 | 78 | 1.7% | 7.6% |
| gap 100, shift 50 | 1-200 | 9.9% | 2,472 | 1,251 | 23.6% | 12.1% |
| gap 100, shift 50 | 201-400 | 29.9% | 5,008 | 4,354 | 47.8% | 42.1% |
| gap 100, shift 50 | 401-800 | 38.6% | 2,764 | 3,824 | 26.4% | 37.0% |
| gap 100, shift 50 | 801+ | 21.6% | 242 | 905 | 2.3% | 8.8% |

The added pairs are now spread over the target lengths more as expected, at both chaining
settings, and still too few fall on long targets.

Rule 2: the comparison favours the new build at gap 100, with a distance from the expected spread of
1,358 against 5,315 before.

The distance is the sum over the four lengths of (added - expected)² / expected, where expected is
the build's own added pairs split by the expected share. It also grows with the number of added
pairs, which is close in the two builds (10,486 before, 10,334 now). It is not a test statistic,
because one query can be in many pairs.

Most of the added pairs are protein20's, and the totals are close because the alphabets move in
opposite directions. At gap 100:

| Alphabet | Added before | Added now | Distance before | Distance now |
|---|---|---|---|---|
| gbmr4 k10 | 1,332 | 633 | 3,510 | 517 |
| hp_lehninger2 k15 | 1,799 | 1,329 | 1,919 | 366 |
| protein20 k5 | 7,355 | 8,372 | 2,365 | 831 |

The distance falls under each alphabet, also when divided by the number of added pairs.

Adding the two searches together overstates how few added pairs fall on long targets. Yeast has more
of its residues in long proteins than E. coli, and most added pairs are in E. coli targets, so the
expected share above, and the grey band in panel b, do not fit either search. Each search with its
own expected share, at gap 100:

| Search | Added before | Added now | 801+: expected share | 801+: before | 801+: now | Distance before | Distance now |
|---|---|---|---|---|---|---|---|
| shuffled E. coli against yeast | 2,621 | 1,815 | 36.6% | 3.1% | 16.0% | 4,830 | 636 |
| shuffled yeast against E. coli | 7,865 | 8,519 | 10.7% | 2.0% | 7.2% | 1,417 | 162 |

In each search the new build is closer to the expected spread, and too few pairs still fall on long
targets.

In the `801+` class the expected share is 21.6%, and the new build's added pairs give it 8.8% at gap
100 (2.3% before).

### Real E. coli queries against yeast

Pairs at or under each cutoff in one build and not in the other, lost / gained:

| Chaining | Alphabet | E = 10 | E = 1 | E = 0.001 |
|---|---|---|---|---|
| gap 30, shift 10 | hp_lehninger2 k15 | 56 / 19 | 9 / 2 | 0 / 0 |
| gap 30, shift 10 | gbmr4 k10 | 88 / 5 | 10 / 1 | 2 / 0 |
| gap 30, shift 10 | protein20 k5 | 44 / 32 | 10 / 6 | 4 / 4 |
| gap 100, shift 50 | hp_lehninger2 k15 | 359 / 77 | 51 / 10 | 0 / 0 |
| gap 100, shift 50 | gbmr4 k10 | 385 / 18 | 39 / 2 | 3 / 4 |
| gap 100, shift 50 | protein20 k5 | 485 / 315 | 72 / 23 | 5 / 6 |

Rule 3: at gap 100 the new build loses 1,229 real-query pairs and gains 410 at E = 10, loses 162 and
gains 35 at E = 1, and loses 8 and gains 10 at E = 0.001, over the three alphabets.

At gap 100 the real queries lose 1.5% of their pairs at E = 10 (1,229 of 80,674) and 1.6% at E = 1
(162 of 10,188). The shuffled E. coli queries, which have no relatives, lose about the same share:
1.6% (1,113 of 68,120) and 1.8% (96 of 5,271). At E = 10 the shares are close under each alphabet. At
E = 1 they differ under two: protein20 loses 4.8% of the real pairs and 16.2% of the shuffled ones, and
hp_lehninger2 1.4% and 0.8%. At E = 0.001 the shuffled E. coli queries have 7 pairs and none changes,
too few to compare with. This search does not say which of the real-query pairs are
relatives.

Under protein20 at gap 100, chaining itself adds chance pairs, in both builds. At E = 1, shuffled
yeast queries find 51 pairs in E. coli without chaining, 1,030 with it before and 931 now, where
6,049 are expected. Shuffled E. coli queries find 244, 339 and 297 in yeast, where 4,391 are
expected.

Tables: [all chance pairs](proteomes_56941518_table1_total_pairs.tsv),
[pairs chaining added](proteomes_56941518_table2_added_pairs.tsv), each also by alphabet and at
E = 1; [counts](proteomes_56941518_counts.tsv),
[every pair that changed side of a cutoff](proteomes_56941518_pairs.tsv),
[commits](proteomes_56941518_commits.txt). The first two come from
`scripts/summarise_proteome_chains.py`, the figure from `scripts/plot_proteome_chains.py`. The
search CSVs and the table of every chain (`chains.tsv`, 8.2 MB) are only on Sherlock, in
`/scratch/users/olgabot/kmerseek-one-database-size/full`.
