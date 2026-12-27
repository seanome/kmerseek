# Decision rule, written before the searches ran

Compare kmerseek 0.6.1 with the fit that starts at the score bin holding one matching k-mer.
That bin is kept. Dropping it as well was tried on saved counts first and left out, because
it moved the four draws of protein20 and funcgroups8 on yeast further apart.

- Settings: polarity4 k = 12, funcgroups8 k = 8, gbmr4 k = 10, protein20 k = 5, and HP
  (`hp_lehninger2`) k = 15 as a control whose fits should not change.
- Four calibration draws each (`--ka-seed` 1 to 4), E. coli and yeast as databases.
- Queries: shuffled, reversed and random proteins, where every hit is chance.
- Measure: pairs found over pairs the E-values promise, at E <= 10 and E <= 1. 1 is right.
  Above 1.25 means E-values are too low, the worse of the two errors.
- For each setting and database, take the median over draws and query kinds of the distance
  from 1, |ln(found / expected)|, over all queries.

The change is worth making the default if that distance falls for polarity4 and funcgroups8,
does not rise by more than 0.05 for any other setting, and no setting gets more groups above
1.25 than before. Otherwise it stays out, and this folder records why.
