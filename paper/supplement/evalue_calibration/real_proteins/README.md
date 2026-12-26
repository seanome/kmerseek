# Does the shuffled fit give right E-values on real proteins?

S1c found the fit on shuffled sequences closest to 1, but its test proteins were shuffled the same
way. Here the queries are real proteins.

## Rule, written on 26 December 2026 before any search ran

Found over expected = pairs found / pairs the E-values promise, among pairs of proteins sharing no
Pfam, InterPro, PANTHER, eggNOG or OrthoDB identifier. "In range" is 0.8 to 1.25. The 15 alphabets
are HP and the 14 others with a default fit in S1c. `gbmr4` and `protein20` are run and shown, but
do not count.

The shuffled fit **holds** when all three are true for both searches (yeast queries on E. coli,
E. coli queries on yeast):

1. at E <= 10 at least 8 of the 15 alphabets are in range;
2. at E <= 10 more alphabets are in range than with the default fit;
3. at E <= 1 at most 3 alphabets are above 1.25 with the lower end of their 95% range.

Pairs of two membrane proteins are reported on their own and do not decide. Reversed proteins are
a second check: every match to them is chance.

## Searches

`run.sbatch`: every 8th protein as query, kmerseek 0.6.1 at commit `3eb942c`, k and search options as
in Part B. Counts: `scripts/evalue_check/found_over_expected.py` of commit `4b14cc2` (PR 189), with the
UniProt 2026_04 labels its README lists.
