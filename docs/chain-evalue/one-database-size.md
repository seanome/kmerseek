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

A chain made at both chaining settings counts twice. Of the 500 chains in both builds, 447 have a higher E-value and 53 a lower one, 0.33 to 2.21
times the old. Without chaining the two builds wrote the same files.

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
