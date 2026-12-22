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

Chaining itself, in both builds, lets more chance pairs through than the search without it: at
gap 100, shift 50, pairs with a shuffle at E <= 10 go from 227 to 234 (hp), 234 to 243 (gbmr4)
and 174 to 191 (protein20); at gap 30, shift 10 only hp moves, 227 to 229. Chains of weak
regions get E-values that are too low (docs/evalue.md, "Chaining"), which this fits.

The check first ran on commit edfceff (job 56734010). Later commits on this release keep a
region whose own Pr(same) gives no positive lambda out of chains, which changes output only
when K × m × n_t is below 1 (for example a 30-residue query against a 40-residue target at
K = 0.0008), and give the script a cleanup step and a separate build folder. Rerun on commit
648b488 (job 56744192, 17 minutes), the summary, pairs and identical files were byte-identical
to the first run's; its commits are in `check_56744192_commits.txt`.

Files: `check_56734010_summary.tsv` (counts per alphabet, chaining and pair kind),
`check_56734010_pairs.tsv` (every changed pair), `check_56734010_identical.tsv`,
`check_56734010_commits.txt`. Figure: `scripts/plot_release_0_6_1_check.py`.
