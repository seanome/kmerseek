# Does a fit from the score of the seed make E-values more accurate?

Written 2026-12-26, before any search result of this comparison was read. It replaces a
first version of the same day, whose searches were cancelled before any wrote a result.

The seed is one full matching k-mer. The option was named `one-kmer` when this was written, and
renamed on 2026-12-27; the rule did not change.

The two sides differ only in `--ka-fit-from`: `every-score` (the default, 0.6.1's fit) and
`seed`. Both sides count places with PR 192's `--ka-area score-length` and use the
fitted K (`--ka-constants fitted`, PR 196).

- Database to choose on: E. coli. Queries: shuffled E. coli, shuffled and reversed yeast,
  and random sequences on a random database.
- Alphabets: all 24, at the first k missing from the human proteome and the first k missing
  from Swiss-Prot (`docs/evalue_check/nullomer_ksizes.tsv` in PR 198). Also protein20 k = 5,
  funcgroups8 k = 8, gbmr4 k = 10 and polarity4 k = 12.
- Settings of each: `--pr-same-from` region-scaled, region-length-scaled and region-database,
  each with and without `--seg-mask`.
- Reading: pairs found over pairs expected, from `at_each_score.py` in PR 198. A setting has
  40 readings: four query sets, E-values above 1 and below 1, all queries together and four
  query-length groups. 1 is right. Above 1, E-values are too low.
- A reading passes at 1.25 or less. A setting's distance from 1 is the mean of |ln reading|
  over its eight readings of all queries together, as in `choose_settings.py`.
  Added 2026-12-27: that script counts a reading below 0.01 as 0.01, since a reading of 0
  would make the distance infinite.

`seed` is better for a setting when it has fewer readings above 1.25, or as many and a
smaller distance. It is worth being the default for an alphabet when it is better in most of
that alphabet's settings and adds no reading above 1.25 in the setting that comes out first.

Yeast is then checked once, on the settings chosen on E. coli and on protein20 k = 5 and
funcgroups8 k = 8. The refits of 2026-12-26 say those two can get worse there: the E-value
at E = 1 varied 1.62 times between random draws (`--ka-seed`) for protein20 k = 5 with either fit, and 8.05 times
when the bin that holds one k-mer was left out too. That comparison, on the same two
databases, is why the bin is kept.

No default changes in this PR.
