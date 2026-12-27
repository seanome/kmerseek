# Does fitting on 1,000 proteins instead of 200 give better E-values?

`kmerseek index` fits K and r_database on `--ka-queries` database proteins, 200 by default.
Which 200 are drawn changes the E-values. This test fits on 200 and on 1,000 and compares.

## Plan, written before any result

- Alphabets, each at the k from which UniRef50 no longer holds every possible k-mer, or for
  `hp_lehninger2` the human proteome: `funcgroups8` k = 8, `hp_lehninger2` k = 19, `gbmr4` k = 10.
- Three draws each (`--ka-seed` 1, 2, 3), everything else at the defaults of PR 193
  (commit 4035268). All 18 runs use that one binary.
- Choose on E. coli and random E. coli. Run yeast once, afterwards.
- A reading is chance pairs found divided by pairs promised, for all query lengths together,
  per search and per E-value cutoff (10, 1, 0.1). 1 is right.

Raise the default only if all three hold on E. coli and random E. coli:

1. The draws move closer together: for each alphabet, the median over its readings of
   (highest draw minus lowest draw) is smaller with 1,000.
2. The readings do not move away from 1: for each alphabet, the mean distance from 1 grows by
   no more than 0.05.
3. No average of three draws goes from 1.25 or below to above 1.25.

If they hold for some alphabets only, the default stays and those alphabets are reported.
Three draws give a rough spread, so a small difference in spread is not evidence.
