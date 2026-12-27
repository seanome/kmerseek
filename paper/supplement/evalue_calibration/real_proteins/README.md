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

## Result

**The shuffled fit holds: all three parts of the rule are met in both searches.** Part 3 is met with
nothing to spare: 3 alphabets are above 1.25 in each search, and 3 is the most allowed.

![Found over expected on real proteins, default and shuffled fit](shuffled_fit_on_real_proteins.png)

Each dot is one alphabet. **a**, pairs of real proteins sharing no identifier. **b**, reversed
queries (all pairs), and pairs of two membrane proteins sharing no identifier. The 95% range counts
pairs as independent, so it is too narrow. Dots on the left or right edge lie beyond the axis; those on
the right carry their value. `gbmr4` and `protein20` do not count in the rule.

| Of 15 alphabets | Yeast on E. coli, default | shuffled | E. coli on yeast, default | shuffled |
|---|--:|--:|--:|--:|
| in range, E <= 10 | 2 | 12 | 1 | 11 |
| in range, E <= 1 | 1 | 9 | 1 | 6 |
| clearly above 1.25, E <= 1 | 0 | 3 | 0 | 3 |
| in range, E <= 0.1 | 1 | 4 | 0 | 6 |
| clearly above 1.25, E <= 0.1 | 0 | 3 | 1 | 4 |
| HP (`hp_lehninger2`), E <= 10 | 0.74 | 0.86 | 0.66 | 0.83 |
| HP, E <= 1 | 0.68 | 0.81 | 0.51 | 0.64 |

Where the shuffled fit is wrong:

- **Too many matches at E <= 1:** `hp_lehninger_hpc3` (1.61 and 1.84), `hp_pbotc_1st_ed_hpc3` (1.64 and
  1.50), `funcgroups8` with yeast queries (1.41), `polarity4` with E. coli queries (1.39).
- **Pairs of two membrane proteins, E <= 10:** 9 of 15 alphabets are clearly above 1.25 with yeast
  queries, against 3 with the default; 5 against 3 with E. coli queries.
- **`protein20`:** 25 and 36 times too many matches at E <= 1. The line was fitted only over
  x = λS from 14 to 16 nats. That is less than one raw score point, which is about 2.8 nats here. K came
  out at 1.3 million and 48 billion. `gbmr4` with E. coli queries: 4.3 times.
- **`gbmr7` with yeast queries:** almost no matches at E <= 10 under either fit (0.0007 default, 0.002
  shuffled).
- **HP queries under 150 residues, E <= 10:** 0.52 in both searches, still too few.

Matches between proteins sharing an identifier, at E <= 0.1, all 15 alphabets added up: 1,256 with the
default and 1,514 with the shuffled fit (yeast queries); 1,219 and 1,442 (E. coli queries).

Not tested: other species, other k, chained regions, larger databases.

## Files

- `found_over_expected.csv`: every count. `pairs_counted` is `unannotated` (no shared identifier),
  `unannotated_membrane`, `unannotated_other`, `annotated`, or `all` (reversed and shuffled queries).
- `verdict.md`: the rule applied by `collect.py`. `not_measured.csv`: searches with no result (none).
- `counts.tar.gz`: raw counts and logs, including each fit. To rebuild:

```bash
mkdir raw && tar xzf counts.tar.gz -C raw && python collect.py raw/counts && python draw.py
```
