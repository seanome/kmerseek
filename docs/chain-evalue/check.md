# What the exact chance changes in chained E-values

Sherlock job 56889584 (9 minutes, peak memory 15.4 GB), `scripts/chain_evalue_check.sbatch`.
It compared kmerseek 0.6.1 (commit 84cda78) with the build that uses the exact chance for a
chain's summed score (commit b59cc63). Queries: the 25 BCL-2-like test proteins. Targets: those
25 plus 500 shuffles of them, each shuffle keeping its protein's counts of adjacent residue
pairs. Each build made its own index and wrote every pair (`--max-evalue inf`), with
hp_lehninger2 k15, gbmr4 k10 and protein20 k5.

Without chaining, the two builds wrote byte-identical files. In both builds, chaining never
raised a pair's lowest E-value.

![The E-value of a chain of two and of three regions against its summed score, and each chain's new E-value over its old one](../images/chain_evalue_exact_25_bcl2.png)

**Chains.** 516 chains are in both builds, and every one got a new E-value: 364 lower, 152
higher. The new value is 0.85 to 4.06 times the old, median 0.94. The large rises are the weak
chains the old formula scored too low. The new build makes 3 chains that 0.6.1 did not,
because their old E-value was above their best region's own. It loses none.

| Chaining | Alphabet | Chains in both | Lower | Higher | New / old, lowest to highest | New chains |
|---|---|---|---|---|---|---|
| gap 30, shift 10 | hp_lehninger2 k15 | 27 | 23 | 4 | 0.90 to 1.32 | 1 |
| gap 30, shift 10 | gbmr4 k10 | 39 | 29 | 10 | 0.90 to 1.62 | 0 |
| gap 30, shift 10 | protein20 k5 | 9 | 9 | 0 | 0.90 to 0.98 | 0 |
| gap 100, shift 50 | hp_lehninger2 k15 | 159 | 94 | 65 | 0.88 to 3.75 | 1 |
| gap 100, shift 50 | gbmr4 k10 | 231 | 158 | 73 | 0.85 to 4.06 | 1 |
| gap 100, shift 50 | protein20 k5 | 51 | 51 | 0 | 0.85 to 0.98 | 0 |

**Pairs.** One pair crosses E = 10, at both chaining settings: BCL2L13 against BAX under gbmr4,
two real proteins, from 10.53 to 9.49. No pair with a shuffle crosses E = 10, and no pair
crosses E = 0.001.

| Chaining | Alphabet | Real pairs at E <= 10, old to new | Shuffle pairs at E <= 10, old to new |
|---|---|---|---|
| gap 30, shift 10 | hp_lehninger2 k15 | 31 to 31 | 229 to 229 |
| gap 30, shift 10 | gbmr4 k10 | 57 to 58 | 234 to 234 |
| gap 30, shift 10 | protein20 k5 | 24 to 24 | 174 to 174 |
| gap 100, shift 50 | hp_lehninger2 k15 | 31 to 31 | 234 to 234 |
| gap 100, shift 50 | gbmr4 k10 | 59 to 60 | 243 to 243 |
| gap 100, shift 50 | protein20 k5 | 24 to 24 | 191 to 191 |

The chain that crosses joins these two regions (E = 16 and 533 alone). The gbmr4 classes are
YFLIVMCWH (h), ADKERNTSQ (p), G and P:

```text
BCL2L13  97 ESSMEDCLAHLGEKVSQELK 116     BCL2L13 139 CTLETTVHASG 149
                  ||   |                                       |
BAX      56 TKKLSECLKRIGDELDSNME 75      BAX      93 FRVAADMFSDG 103
3 of 20 residues identical               1 of 11 residues identical

            ppphpphhphhGpphppphp                     hphppphhppG
            ||||||||| ||||||||||                     |||||||||||
            ppphpphhpphGpphppphp                     hphppphhppG
19 of 20 classes the same                11 of 11 classes the same
```

**Checks.** `scripts/check_weak_chains.py` found the regions of all 519 chains of the new build
among the rows of its search without chaining. Each chain's E-value agrees, to 1 part in a
million, with the chance worked out separately in `scripts/chain_chance.py`. It also agrees
with 4 million random draws: the largest difference is 2.3 standard errors, over the chains
common enough for the draws to measure (E above 0.01).

Chains of protein20 shuffles are still more numerous than the model predicts for strong
chains: at gap 100, shift 50, 32 have E <= 1, against 23.8 expected (12,500 query-shuffle pairs
/ 525 targets). This change does not address that.

Three unit tests have a new expected E-value for the same reason. Their made-up pairs, drawn by
`scripts/plot_chain_test_pairs.py`:

![The matched regions of three test pairs, with the chain's E-value before and after](../images/chain_evalue_test_pairs.png)

Files: `check_56889584_summary.tsv` (counts), `check_56889584_pairs.tsv` (every pair whose
lowest E-value or row count changed), `check_56889584_chains.tsv` (every chain of the new build,
with its summed score, its E-value, the old formula's E-value `e_large_t` and the random draws'
`e_true`), `check_56889584_commits.txt`. Figure: `scripts/plot_weak_chains.py`.
