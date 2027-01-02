# What 0.6.1 changes against 0.6.0

Sherlock job 56734010 (17 minutes), `scripts/release_0_6_1_check.sbatch`. It compared release
0.6.0 (commit 7adb89a) with 0.6.1 (commit edfceff). Queries: the 25 BCL-2-like test proteins.
Targets: those 25 plus 500 shuffles of them, each shuffle keeping its protein's counts of
adjacent residue pairs. Each build made its own index and wrote every pair
(`--max-evalue inf`).

Without chaining, the two builds wrote byte-identical CSV files for hp_lehninger2 k15,
gbmr4 k10 and protein20 k5.

With chaining, a pair changes only when 0.6.0 made a chain worse than its best region; 0.6.1
writes that chain's regions as separate rows. `check_56734010_pairs.tsv` has 24 rows, one per
pair and chaining setting; they are 21 different pairs, because 3 changed in the same way at
both settings. In 23 of the 24 rows, 0.6.1 gives a lower lowest E-value than 0.6.0; in the
other (BCL2L11 against a shuffle of TP53BP2, gap 100) the lowest E-value is the same and only
the row count differs, so the table counts 23. In all 24, 0.6.1's lowest E-value equals that
of the search without chaining. Pair counts below add up the three alphabets.

| Chaining | Real protein pairs changed | Pairs with a shuffle changed | Pairs at E <= 10, 0.6.0 to 0.6.1 |
|---|---|---|---|
| gap 30, shift 10 (the analysis pipelines) | 1 of 992 | 2 of 18,340 | no change |
| gap 100, shift 50 | 5 of 992 | 15 of 18,340 | real 30 to 31 (hp); shuffles 233 to 234 (hp), 242 to 243 (gbmr4) |

At gap 30, shift 10 the real pair that changed is BBC3 against BCL2L13, from E = 83.6 to
83.3. No pair crossed E = 10 or E = 0.001. At gap 100, shift 50, 0.6.0 dropped one real
pair and two shuffle pairs at E <= 10 that its own search without chaining kept; 0.6.1
dropped none.

![Each pair whose lowest E-value or row count differs between 0.6.0 and 0.6.1. The three gap-30 pairs also changed, to the same values, at gap 100, so each small filled circle sits inside an open square](../images/release_0_6_1_check_25_bcl2.png)

Chaining itself, in 0.6.1, lets more chance pairs through than the search without it: at
gap 100, shift 50, pairs with a shuffle at E <= 10 go from 227 to 234 (hp), 234 to 243 (gbmr4)
and 174 to 191 (protein20); at gap 30, shift 10 only hp moves, 227 to 229.

These extra pairs are not caused by the chain formula's error for weak chains
([docs/evalue.md](../evalue.md), "Chaining"). That formula turns a chain's summed score into an
E-value. The summed score adds, over the chain's regions, each region's score in nats
(natural-log units) less the size of the search: λ S − ln(K m n_t), where S is the region's
raw score, λ (lambda) the factor that turns it into nats, K the Karlin-Altschul constant, m the
query's length and n_t the target's. For
every chain, `scripts/check_weak_chains.py` finds the chain's regions among the rows of the
search without chaining, rebuilds the summed score from them, checks that it gives the written
E-value, and computes the E-value from the true chance: 4 million random draws, counting only
draws in which every region's own λ S − ln(K m n_t) is above 0, since a region at 0 or below
never joins a chain. All 516 chains were rebuilt; the result is `check_56844794_chains.tsv`.
An `e_true` of 0 there means that no draw reached the chain's summed score: one draw is an E-value of about
1.3e-4 (525 targets / 4 million). All 35 chains that keep an extra shuffle pair (7, 9 and 17 at
gap 100; 2 for hp at gap 30; 33 of two regions and 2 of three) have summed scores of 4.8 or
more, where the formula and the true chance are close (for two regions at 4.8, E = 10.4 from
the formula and 9.4 from the true chance, with a standard error of 0.03 from the number of
draws): every one of them is still at E <= 10 with the true chance. The formula's E-value is
highest at a summed score of r − 1 for a chain of r regions, and below that it gives a weaker
chain a lower E-value. The 79 chains below that peak (76 of two regions and 3 of three; hp and
gbmr4 at gap 100, 32 and 43; 4 at gap 30) were all written with E-values of 19.8 or more, so
none was kept at E <= 10. The extra pairs are regions, each above E = 10 alone, that together
are as unlikely by chance as the formula says.

![Every chain at gap 100, shift 50: its summed score against its written E-value, with the E-value of a two-region chain from the formula and from the true chance. Six chains have summed scores above 14 and E-values below 0.001 and lie outside the axes: 1 of the 159 for hp_lehninger2, 1 of the 231 for gbmr4 and 4 of the 51 for protein20. The E-value axis is spaced by ratio: 0.01 to 0.1 takes as much room as 10 to 100](../images/release_0_6_1_check_chain_scores_25_bcl2.png)

The check first ran on commit edfceff (job 56734010). Later commits on this release keep a
region out of chains when its own Pr(same), the chance that a query residue and a target
residue fall in the same class, gives no positive lambda. That changes output only when K × m × n_t is below 1 (for example a 30-residue
query against a 40-residue target at K = 0.0008). They also give the script a cleanup step and
a separate build folder. Rerun on commit
648b488 (job 56744192, 17 minutes), the summary, pairs and identical files were byte-identical
to the first run's; its commits are in `check_56744192_commits.txt`. Commit 3c4a858 changes
what happens to a chain worse than its best region: its weaker end region is written on its own
and the rest is chained again, where before every region became its own row. Rerun on that
commit (job 56839666, 15 minutes), all nine 0.6.1 search files were byte-identical to job
56744192's, so the new rule changed no row in this check (`check_56839666_commits.txt`).
Commit 51d3fab lets the region that closed such a chain join what is left of it. Rerun on that
commit (job 56844794, 34 minutes, with both builds made from scratch), all nine 0.6.1 search
files and the summary, pairs and identical files were again byte-identical
(`check_56844794_commits.txt`); the chain table and its figure come from this run.

Files: `check_56734010_summary.tsv` (counts per alphabet, chaining and pair kind),
`check_56734010_pairs.tsv` (every changed pair), `check_56734010_identical.tsv`,
`check_56734010_commits.txt`, `check_56844794_chains.tsv` (every chain with its summed score
and both E-values), `check_56844794_chance_hits.tsv` and
`check_56844794_chance_hits_region_lengths.tsv` (shuffle pairs at three E-value cutoffs
against the count right E-values give, and the lengths of their regions; written by
`scripts/count_shuffle_chance_hits.py` from this run's searches without chaining). Figures:
`scripts/plot_release_0_6_1_check.py`, `scripts/plot_weak_chains.py`,
`scripts/plot_shuffle_chance_hits.py`.

The 0.6.1 container image and its test, and what the chance-hit tables show: [image.md](image.md),
section "Chance hits among the shuffles".
