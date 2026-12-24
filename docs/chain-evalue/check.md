# What the exact chance changes in chained E-values

With `--chain-max-gap`, kmerseek joins matched regions that follow each other on both proteins
into one row, a chain. "Gap 30, shift 10" means at most 30 residues between neighbouring
regions, and at most 10 residues of insertion or deletion away from the chain's first region.
A chain's summed score adds up its regions' scores, each less the size of the search. The exact
chance is the chance that an unrelated pair has that many regions, all scoring above 0, with a
sum at least as high. [How it is worked out](../evalue.md#chaining---chain-max-gap---chain-max-shift).

Sherlock job 56889584 (9 minutes, peak memory 15.4 GB), `scripts/chain_evalue_check.sbatch`.
It compared kmerseek 0.6.1 (commit 84cda78) with the build that uses the exact chance for a
chain's summed score (commit b59cc63). Queries: the 25 BCL-2-like test proteins. Targets: those
25 plus 500 shuffles of them, each shuffle keeping its protein's counts of adjacent residue
pairs. Each build made its own index and wrote every pair (`--max-evalue inf`), with
hp_lehninger2 k15, gbmr4 k10 and protein20 k5.

Without chaining, the two builds wrote byte-identical files. In both builds, chaining never
raised a pair's lowest E-value.

![The E-value of a chain of two and of three regions against its summed score, and each chain's new E-value over its old one](../images/chain_evalue_exact_25_bcl2.png)

**Chains.** Counting each chaining setting separately, 516 chains are in both builds (449
different chains, 67 of them at both settings), and every one got a new E-value: 364 lower, 152
higher. The new value is 0.85 to 4.06 times the old, median 0.94. The large rises are the weak
chains the old formula scored too low. The new build makes 3 chains that 0.6.1 did not (2
different chains, one of them at both settings), because their old E-value was above their best
region's own. It loses none.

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
common enough for the draws to measure (E above 0.01, 499 chains).

**Chains with a shuffled protein.** At gap 100, shift 50, 32 chains of protein20 shuffles have
E <= 1. 31 of them join a protein to a shuffle of itself, which keeps some short stretches of
the protein, so the pair is not unrelated. Among the 12,000 pairs of a query with another
protein's shuffle there is 1 such chain (BNIP3L with a shuffle of BNIP3, its paralog), where an
exact E-value would give 22.9 (12,000 / 525 targets). So chained E-values are too high for
unrelated proteins here, not too low. The chance used does not count that a chain's regions must
also lie in order and close together, which would make it smaller.

Four unit tests have a new expected E-value for the same reason. Their made-up pairs, drawn by
`scripts/plot_chain_test_pairs.py`:

![The matched regions of the four test pairs, with the chain's E-value before and after](../images/chain_evalue_test_pairs.png)

Files: `check_56889584_summary.tsv` (counts), `check_56889584_pairs.tsv` (every pair whose
lowest E-value or row count changed), `check_56889584_chains.tsv` (every chain of the new build,
with its summed score, its E-value, the old formula's E-value `e_large_t`, the random draws'
`e_true` and the E-value 0.6.1 wrote, `e_old`), `check_56889584_commits.txt`. The job writes all
but the chains table, which `scripts/check_weak_chains.py` makes from the job's CSVs; the job's
own `chains.tsv` is a different table. Figure: `scripts/plot_weak_chains.py`.
