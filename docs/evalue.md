# How a region gets an E-value

`kmerseek search` scores every extended region the way BLAST
scores an ungapped alignment, and reports the result in two CSV columns: `region_ka_evalue`,
the number of regions at least this good expected between an unrelated query and the
whole database (smaller is better), and `region_ka_bits`, the same evidence on BLAST's
bit scale (larger is better). A region that was not extended, whose own `u` gives no
positive λ, or that was searched with no K has an empty `region_ka_evalue`, and is ranked
by `region_run_evalue` times (1 − u) / ln(1 / u) instead (`region_evalue`, source
`run_step`). u is the row's `region_pr_same`: the chance that a query position and a
target position fall in the same class, counted by `--pr-same-from` (below);
the README section "E-values in the CSV" lists every E-value column. This page names every quantity in the formula, says where
each one comes from, and shows the fit that supplies the two constants. The code is in
`src/rust/evalue.rs` and the search side of `src/rust/search.rs`.

```
E    = K × m × n × e^(-λ_pair × r_database × S)
bits = (λ_pair × r_database × S - ln K) / ln 2
```

m × n counts every pair of a query and a database position. An index fitted with `--ka-area
score-length` has a smaller count in its place ([below](#where-a-chance-region-can-start---ka-area)).

## Why regions are extended at all

An exact run in the encoded alphabet is a seed, not the match. Between remote homologs
the hydrophobic/polar class of aligned residues agrees far above chance per position
(the copy rate, Cohen's κ, is 0.46 at 20-30% identity, twice the 20-letter alphabet's),
but the longest exact HP run between such pairs averages 12 residues, so almost none of them
share an exact 23-mer, the seed length of the exact arm (2024-kmerseek-analysis notebook
230). Unless a section gives another k, every benchmark and every fitted constant below is at
k = 12: the longest seed that about half of the true pairs at 20-30% identity still share.

## The score of a region

A region starts as an exact shared k-mer. From each end the search walks outward one
residue at a time along the stored encoded sequences, adding 1 where query and target
fall in the same class and subtracting C where they differ, and remembers the best score
it has seen. It stops when the score has fallen X below that best, then cuts the region
back to where the best was. Seeds on one diagonal whose walks meet are merged.

- `S = matches - C × mismatches`: the raw score of the region.
- `C`: the mismatch penalty, `--extend-mismatch-penalty`. When it is not given, the
  penalty the index's fit was made for, 2 unless the index was built with another; 0
  turns extension and this score off. The benchmarks and the fitted constants use C = 2.
- `X`: the give-up margin (BLAST's X-drop), `--extend-xdrop`, default 8. With C = 2,
  four disagreeing positions in a row cost 8 and end the walk.
- `m`: query length in residues.
- `n`: residues in the database, counted when the index is built. The fit below uses the
  same count for N, so K and n are in the same units.

The test `test_cli_search_extend_mismatch_penalty` shows one region before and after:
the BH1 match between CED9 and human BCL2 is an exact 19-residue run at k = 12, and with
C = 2, X = 8 it grows 7 residues to the right across two class flips.

## λ_pair: what one point of score is worth for this pair

Between two sequences that match by chance at half their positions a point is hard to
earn; between two membrane proteins that match at two thirds of their positions by luck
it is cheap. λ_pair converts a raw score into nats for the pair at hand. A nat is the
natural-log unit of chance: a region worth x nats is as rare as e^(−x) between
unrelated sequences.

- `u` (`match_prob` in the code; `region_pr_same` in the CSV): the chance that two
  positions drawn at random, one from the query and one from the target, land in the same
  class. `--pr-same-from` says what it is counted from. With `region` it is counted from
  the region's own agreeing positions, with pseudo-counts from the two proteins. The
  default, `region-length-scaled`, scales that by the overlap of the two proteins' class
  compositions, less as the region's agreeing positions grow. With `pair` it is the sum
  over classes of p_query × p_target from this pair's own class frequencies (Schäffer et
  al. 2001). None of the three is one database-wide value. A
  balanced pair in a two-class alphabet has u ≈ 0.5; a pair of mostly hydrophobic
  sequences has u near 1.
- `λ_pair`: the positive root of `u·e^λ + (1-u)·e^(-Cλ) = 1` (Karlin & Altschul 1990),
  solved by bisection for each region's u. A positive root exists only when a random aligned
  position has a negative expected score, that is when `u < C/(1+C)` (2/3 at C = 2).
  Above that line, agreeing is what the two compositions do by chance: λ_pair is 0 and no
  run of agreement is significant at any length. The Poisson count saw a membrane helix
  against any other membrane helix as a long exact run; this score does not.

![λ_pair against u at C = 2: the root falls to 0 at u = 2/3](images/karlin_altschul_lambda_vs_u.png)

Worked example: BCL2 (human, P10415) against CED9 (worm) in `hp_thomas_dill2`. Both are
about half hydrophobic, so u = 0.5 and λ_pair = 0.481 nats per point at C = 2. A region
with 48 agreeing positions and 4 disagreeing has S = 48 − 2 × 4 = 40, worth
0.481 × 40 = 19.2 nats under the independent-positions model.

## r_database and K: two numbers per index, measured when it is built

The λ_pair equation assumes each residue is drawn like a weighted coin flip with no
memory of the residue before it. Real proteins have memory: a hydrophobic residue is more
often followed by another (membrane segments, cores), and helices and strands repeat
with a period. So real sequences may reach a given score more easily than coin flips
would, and the E-value needs two corrections that the closed form cannot give:

- `r_database`: the factor by which real sequences in this database change the value of a
  point. 1.00 means the equation is right as it stands. 0.947 (SCOPe40) means one point is
  worth 5% fewer nats than the equation says: the BCL2/CED9 region above is worth
  0.481 × 0.947 × 40 = 18.2 nats and its E-value is e^(19.2 − 18.2) = 2.8× larger than
  under independence. 0.85 (Swiss-Prot) makes it 16.3 nats and the E-value 19× larger.
- `K`: the fraction of the counted places that start a region (see `--ka-area` below for
  which places; the K values here were fitted with all m × n). Places
  next to each other on one diagonal belong to the same run of agreement, and a region only
  exists where an exact seed matched, so K is well under 1: 0.020 on SCOPe40, 0.014 to
  0.018 on Swiss-Prot, 0.011 on UniRef50, all at `hp_thomas_dill2` k = 12, C = 2.

Both are fitted by `kmerseek index` and stored in the index under their C and X, made
with the index's `--pr-same-from` value, since every region's Pr(same) depends on it. A
search with the same pair and the same `--pr-same-from` reads them back; a search with
another pair fits its own on `--ka-queries` database sequences first. A search with
another `--pr-same-from` still extends at the stored C and X but does not use the stored
K: it fits its own, or takes `--ka-k`. When there is no fit and no `--ka-k`, the search
still extends every region, but leaves `region_ka_bits` and `region_ka_evalue` empty and
reports `region_run_evalue` × (1 − u) / ln(1 / u) as `region_evalue`; the
search log says why there is no fit.

`--ka-k` alone keeps the closed-form λ (r_database 1). `--ka-k` with `--ka-r-database` is a
whole fit given by hand, such as the one another index stored: copy `k` and `r_database`
from that index's `kmerseek index --ka-survival-out` CSV. A fit holds only for the
mismatch penalty C, give-up margin X and `--pr-same-from` value it was made with, which
the CSV's `mismatch_penalty`, `xdrop` and `pr_same_from` columns give, so search with the
same `--extend-mismatch-penalty`, `--extend-xdrop` and `--pr-same-from`; nothing checks
this. Its `ka_area` column must be `residues`, since `--ka-k` always counts m × n. If two indexes
have the same class composition and length distribution, then searched with one fit they
differ only in their size n, and their E-values differ by the factor n₁ / n₂ for the same
score. If their compositions differ, the closed-form λ differs per pair and the ratio is
not n₁ / n₂.

How the fit works:

1. Take 200 sequences from the database itself (`--ka-queries`, `--ka-seed`) and search
   each against the whole index exactly as a user's query would be searched (C = 2, X = 8,
   every filter off). Hits of a sequence on its own database entry are dropped.
2. For every region of every pair, compute x = λ_pair × S: the region's raw score in the
   pair's own units, in nats, so a region at x = 15 is as rare as e^(−15) under the
   independent-positions model.
3. Count the regions in bins of x half a nat wide and plot ln(count) against x. If the
   model were right the points would fall on a straight line of slope −1, and the line's
   height would give K.
4. Fit a straight line. Minus its slope is r_database. K comes from the height:
   count in the bin at x = K × A × (1 − e^(−r_database × w)) × e^(−r_database × x), with w = 0.5 nat the
   bin width (Altschul & Gish 1996; Pearson 1998) and A the number of places counted. With
   `--ka-area residues` A is L × N, L the residues in the 200 queries and N the residues in
   the database. With `--ka-area score-length` A is a different number in each bin, so the
   line goes through ln(count / A) in the same eight bins.
5. Decide which bins to fit. Some of the 200 sequences have relatives in the database,
   and related pairs produce regions with high x that unrelated pairs never would. Those
   bins must not be fitted. To find where they begin, the same 200 sequences are shuffled
   so that every pair of neighbouring residues occurs as often as in the original (this
   keeps the lengths of hydrophobic runs; Altschul & Erickson 1985, Kandel et al. 1996;
   `--ka-reference shuffled-dipeptide`), searched the same way, and counted in the same
   bins. Shuffled sequences have no relatives. Bin by bin, ln(real count) − ln(shuffled
   count) is taken; where the real sequences have only the structure the shuffle keeps,
   that difference is flat. Counts have noise of about the square root of the count. The
   first bin where the difference rises more than twice that noise above a line through
   its eight lowest bins is where relatives begin, and the fit stops there. The line is read off the eight highest bins below that point.

The fit goes to the count in each bin, not the count at or above it, because a plateau
of related pairs far up the axis would add a constant to every summed count below it and
flatten the slope there too. And it fits x rather than the raw score S because Swiss-Prot
holds pairs of membrane and low-complexity proteins whose raw scores run past 60 while
ordinary pairs stop near 45; in x each pair is already on its own λ_pair, and the biased
pairs sit at x = 0, out of the way.

![Region score distributions on SCOPe40, a Swiss-Prot sample and a UniRef50 sample, with the fitted line and the dipeptide-shuffled reference](images/ka_fit_three_databases.png)

Top row: regions in each half-nat bin of x, the points the line is fitted to; grey
triangles are the same queries shuffled keeping dipeptides. Bottom row: the same regions
summed. Grey band: the 8 bins used. Dotted line: 30 regions, below which a bin is not
fitted. ± is the standard error of r_database. Drawn by `scripts/plot_ka_survival.py` from
the curves under `images/ka_fit_curves/`, which `kmerseek index --ka-survival-out` writes.

```bash
python scripts/plot_ka_survival.py docs/images/ka_fit_curves/{scope40,swissprot_sample15000,uniref50_sample15000}_database.csv \
    -o docs/images/ka_fit_three_databases.png \
    --labels "SCOPe40 (15,177 domains)" "Swiss-Prot, 15,000 of 575,748 sequences" "UniRef50, 15,000 of 38.8 M sequences" \
    --subtitle "hp_thomas_dill2 k = 12, C = 2, X = 8, 200 database queries each"
```

| database | sequences | residues indexed (N) | r_database | K | bins fitted (x, nats) | relatives begin at |
|---|---|---|---|---|---|---|
| SCOPe40 | 15,177 | 2,805,012 | 0.947 ± 0.015 | 0.0205 | 13.5 to 17.5 | not reached |
| Swiss-Prot sample | 15,000 of 575,748 | 5,369,879 | 0.883 ± 0.004 | 0.0178 | 8.0 to 12.0 | x = 12.0 |
| Swiss-Prot sample | 60,000 of 575,748 | 20,618,766 | 0.847 ± 0.005 | 0.0135 | 7.0 to 11.0 | x = 11.0 |
| UniRef50 sample | 15,000 of 38.8 M | 4,688,826 | 0.810 ± 0.003 | 0.0106 | 7.0 to 11.0 | x = 11.0 |

(`hp_thomas_dill2` k = 12, C = 2, X = 8, 200 database queries, seed 1, fitted with
`--ka-area residues`.) N is the residues
the index holds, which is n in every E-value: the Swiss-Prot samples lose 411 and 4,368
sequences that repeat one already indexed. The samples were drawn with
`scripts/sample_fasta.py` (seed 1) from UniProt Swiss-Prot 2026_03 (575,748 sequences,
MD5 bc9d398533e6df582b563c6c03093bd0) and UniRef50 (38,794,121 sequences, MD5
3228886e9d749f050f60e9a0ce1f727d), and each fit was run by `scripts/ka_fit_curve.sbatch`.
SCOPe40 domains behave almost like independent positions. Full-length proteins do not:
every E-value on a proteome is larger than the closed form would give. The two Swiss-Prot
samples differ by 4% in r_database and 32% in K. For a 200-residue query against all of
Swiss-Prot, the 15,000-sequence fit gives an E-value 0.77 times the 60,000-sequence fit's
at x = 15 and 0.54 times at x = 25. A smaller sample makes E-values smaller, so fit on the
larger one; with one sample of each size, how much of the gap is sample size and how much
is the draw is not known.

What the numbers mean for a hit, for a 200-residue query, with every one of the m × n places
counted (`--ka-area residues`, which is not the default of `hp_thomas_dill2` for a new index):

| database | E at x = 15 | E at x = 20 | E at x = 25 |
|---|---|---|---|
| SCOPe40 (n = 2.8 M) | 7.8 | 0.068 | 6.0e-4 |
| Swiss-Prot, full (n = 209 M, 60,000-sample fit) | 1.7e3 | 25 | 0.36 |

## Where a chance region can start: `--ka-area`

The E-value is K times the number of places a region could start times how rare its score
is. Counting every pair of a query position and a database position gives m × n. That is too
many: a region of 45 residues cannot start at position 100 of a protein of 120 residues,
because it would run off the end. It has 120 − 45 + 1 = 76 places to start, not 120. One K
has to serve all queries, so counting m × n makes the E-values of short queries too high.

`--ka-area score-length` counts only the places that fit. It is the default for a new index in
every alphabet but `gbmr4`, `hp_lehninger2`, `hp_lehninger_c_nonpolar2` and `hp_pbotc_1st_ed2`
(see below):

```
E = K × places × e^(−r_database × x)
places = max(1, m − ℓ(x) + 1) × max(1, Σ over database sequences t of max(0, n_t − ℓ(x) + 1))
```

- `x`: the region's score in nats, λ_region × S, before r_database.
- `ℓ(x)`: the mean length of the chance regions that score x. It is measured on the regions
  the fit counted, and is never the length of the region being scored. Two regions with the
  same x, query and database get the same E-value, whatever their lengths.
- `m`, `n_t`: the lengths of the query and of database sequence t. The index stores how many
  sequences it has of each length.
- `max(0, …)`: a database sequence too short for the region has no place, not a negative number.
- `max(1, …)`: at least one place in the query and one in the database. ℓ(x) is a mean, so
  shorter regions with the same score exist, and one can turn up in a query shorter than ℓ(x).

ℓ(x) has one value for each half-nat bin. A bin with 30 or more regions, no higher than the
top bin of the fit, has its own mean. A bin between two of those takes the straight line
between them, and a bin below all of them takes the lowest one's mean. A bin above them
follows the least-squares line of ℓ against the bin through the fitted bins, each weighted
by its number of regions; a falling line counts as flat. `kmerseek index --ka-survival-out`
writes the values as `mean_region_length`, and `mean_region_length_from` says which of these
gave each one (`own`, `between`, `below`, `above`).

K and r_database are fitted with the same count, so a K from one count is wrong with the
other. The index stores which count its fit used and the search follows it: there is no
option on `kmerseek search`. `kmerseek calibrate --ka-area` replaces the fit and its count
together. These cases count m × n, as `--ka-area residues` does:

- an index whose fit stores no count, as kmerseek 0.6.1 and earlier made them;
- a K given by hand with `--ka-k`;
- a fit made by a search or by `kmerseek calibrate` without `--ka-area`, for an index that has no
  fit yet: it was built with `--ka-queries 0`, or its fit was refused. The index does not store
  which count was asked for, so pass `--ka-area` again;
- a fit whose counts per place do not fall along a line, because the places fall as fast as the
  counts do from one score to the next; the log says so.

The search log says which count was used and why. Chains and the run E-value do not use this
count, but a chain's E-value reads K and r_database from the same fit. With a `score-length`
fit it is therefore too high, and more so with each member. On E. coli, for a query and a target
of 300 residues and every member at x = 15, a chain gets this many times the E-value a `residues`
fit gives it:

| members | `protein20`, k = 5 | `gbmr4`, k = 10 | two-class `hp_` alphabets, k = 15 |
|---|---|---|---|
| 2 | 1.06 | 1.3 | 2.1 to 2.4 |
| 3 | 1.10 | 1.5 | 3.0 to 3.6 |

A chain is only made when its E-value is not above its strongest member's, so fewer chains are
made.

### How close the two counts come to 1

Chance pairs found, divided by the number the E-values promise: 1 is right, and above 1 means
E-values are too low, which is the worse mistake. The limit is 1.25, set before the runs. Each entry is `residues`,
then `score-length`. The first four columns are shuffled E. coli proteins under 150 residues;
the last two count the readings above 1.25 over every kind of query, cutoff and query length (75
readings on E. coli, 60 on yeast). k is 5 for `protein20`, 10 for `gbmr4` and 15 for
the `hp_` alphabets.

| alphabet | default | E. coli, E ≤ 10 | E. coli, E ≤ 0.1 | yeast, E ≤ 10 | yeast, E ≤ 0.1 | above 1.25, E. coli | above 1.25, yeast |
|---|---|---|---|---|---|---|---|
| protein20 | `score-length` | 0.55, 0.56 | 0.00, 0.00 | 0.78, 0.79 | 0.00, 0.00 | 8, 8 | 0, 0 |
| gbmr4 | `residues` | 0.58, 0.73 | 0.42, 0.67 | 0.48, 0.74 | 0.67, 0.84 | 5, 5 | 2, 3 |
| hp_kyte_doolittle2 | `score-length` | 0.44, 0.90 | 0.08, 1.18 | 0.25, 1.45 | 0.00, 2.52 | 0, 3 | 0, 10 |
| hp_lehninger2 | `residues` | 0.46, 0.89 | 0.08, 0.84 | 0.44, 0.91 | 1.43, 2.10 | 1, 5 | 1, 4 |
| hp_lehninger_c_nonpolar2 | `residues` | 0.43, 0.87 | 0.08, 1.26 | 0.43, 1.06 | 1.51, 2.10 | 2, 6 | 1, 4 |
| hp_pbotc_1st_ed2 | `residues` | 0.48, 0.77 | 0.17, 1.09 | 0.34, 0.88 | 0.25, 0.92 | 4, 4 | 1, 4 |
| hp_thomas_dill2 | `score-length` | 0.40, 0.75 | 0.25, 0.92 | 0.28, 0.95 | 0.00, 1.43 | 0, 1 | 0, 7 |
| hp_thomas_dill_no_c2 | `score-length` | 0.39, 0.71 | 0.25, 0.50 | 0.28, 0.97 | 0.00, 2.27 | 0, 1 | 1, 8 |

`residues` gives short queries E-values that are too high: in the
reduced alphabets shuffled ones find 0.25 to 0.58 of the chance pairs promised at E ≤ 10.
`score-length` brings them nearer 1 at E ≤ 10, and at strict cutoffs overshoots in some
alphabets. The highest reading is 3.19: reversed E. coli queries under 150 residues on yeast at
E ≤ 0.1, in `hp_thomas_dill2` and `hp_thomas_dill_no_c2`.

The defaults were chosen on E. coli alone, at the k above ([longer k](#the-two-counts-at-longer-k)), over
the groups of random and shuffled queries. A count with no group above 1.25 is taken before one that has
any. If both have one, or neither has, `score-length` is taken when it is closer to 1 in more groups than
it is further away in, and lifts none above 1.25 that `residues` kept below it
([choice.csv](ka_area/choice.csv)). **For `hp_kyte_doolittle2`, `hp_thomas_dill2` and
`hp_thomas_dill_no_c2` that choice did not hold on yeast**, where `score-length` has 7 to 10 readings
above 1.25 and `residues` has 0 or 1. Use `--ka-area residues` with them when an E-value that is too
low costs more than one that is too high. `protein20` reads the same with both counts to within
0.16, since its measured chance regions are 5 to 8 residues long. The other alphabets have not been
measured.

**The choice partly rests on few pairs.** The groups at E ≤ 0.1 hold few chance pairs, and one group
above 1.25 is enough to keep `residues`. In `gbmr4` that is one group with 15 pairs where 11.9 are
expected. If every E-value were right, 15 or more would still turn up 22 times in 100. In
`hp_lehninger2` and `hp_lehninger_c_nonpolar2` the groups with most pairs, 150 where 119 are
expected and 78 where 55.1 are, are above 1 by more than chance gives (3 and 2 times in 1,000). In
`hp_pbotc_1st_ed2` it is two groups, with 18 and 15 pairs where 11.9 are expected (6 and 22 times in
100).

At E ≤ 10, `protein20` reads low because of what the search leaves out. `kmerseek search` drops pairs that
share fewer than two k-mers, but K is fitted on regions of pairs that share one or more. Chance pairs in
`protein20` mostly share one 5-mer. With `--min-shared-kmers 1`, k = 5, for queries under 150
residues on E. coli:

| queries | count | E ≤ 10, two or more shared | E ≤ 10, one or more | E ≤ 1, two or more shared | E ≤ 1, one or more |
|---|---|---|---|---|---|
| shuffled E. coli | `residues` | 0.55 | 1.91 | 0.37 | 0.38 |
| shuffled E. coli | `score-length` | 0.56 | 2.04 | 0.43 | 0.47 |
| random, on a random database | `residues` | 0.57 | 1.14 | 0.43 | 0.43 |
| random, on a random database | `score-length` | 0.57 | 1.24 | 0.45 | 0.45 |

So counting every pair, short shuffled queries find twice the pairs promised at E ≤ 10. At E ≤ 1 they
find fewer than half either way, so the pairs the search drops are not the reason there.

![Chance pairs found over expected for queries under 150 residues, every alphabet and count](images/ka_area_short_queries.png)

Orange counts every position (`residues`); blue counts only the places where the region fits
(`score-length`). A grey cross marks a group in which no pair was found. In all six two-class (`hp_`) alphabets AFILMV are in
the hydrophobic class and DEHKNQRST in the polar one; C, G, P, W and Y change sides
([table](../README.md#alphabets)).

**Why the query and the database each count at least one place.** ℓ(x) grows with the score and passes
51 residues at x = 13.5 in `hp_lehninger2`, so a query of 51 residues has no place left above that. One
`max(1, …)` around the whole product would then count one place in all and throw away the database's
million places. One random query of 51 residues has a 43-residue chance region that would get
E = 4.5e-9 that way, and gets 0.0049 with a `max(1, …)` on each side. It is residues 8 to 50 of the random copy of LOMR_ECOLI (P77184)
against 188 to 230 of the random copy of CSGG_ECOLI (P0AEA2). In `hp_lehninger2` (h: AFGILMPVWY; p: the rest) 40 of the 43
positions agree, and 5 of the 43 residues are the same:

```
LOMR random    8  AHLREPNYRLYRTALFIHGNRVLLLFSLDETLVQVNPDHHLAK  50
                  hphpphphphhpphhhhphpphhhhhphppphhphphppphhp
                  ||||||||||||||||||||||| || ||||| ||||||||||
                  hphpphphphhpphhhhphpphhphhhhppphpphphppphhp
CSGG random  188  VDARQLTVCWPKQAVLAHANKLFDIAMYREDYNELQARDRIGS  230
```

![Chance pairs found over expected by query length](images/ka_area_found_over_expected.png)

The same by query length, E. coli database.

![Mean length of chance regions against their score](images/ka_area_region_lengths.png)

E. coli database. A gap is a score no calibration region had. The point at x = 0 also holds the
regions that have no score, which is why it is high in `gbmr4`; the fit does not use it.

![Mean length of chance regions and the places counted for whole BCL-2 and for its first 51 residues](images/ka_area_bcl2_places.png)

The test `same_x_same_evalue`: 25 BCL-2 family proteins as the database, `hp_lehninger2`, k = 12. (a)
Mean length of chance regions. (b) Places in the query: the first 51 residues of BCL-2 have one
place left once chance regions are longer than the query. (c) Places in the database, which keeps
its own floor and stays in the thousands. A region that scores 14 gets the same E-value whether it is 20 or
200 residues long. The data are in [`ka_area/bcl2_places.csv`](ka_area/bcl2_places.csv).

**A higher score can get a higher E-value.** Each bin's ℓ(x) is a mean over as few as 30 regions, so
it can drop from one bin to the next, and the places then go up. It matters for a query about as
long as ℓ(x): in `hp_thomas_dill2` on E. coli, ℓ falls from 60.9 to 59.7 residues at x = 16, and
for a query of 61 residues E is 2.1 times higher just above that score than just below it.

### The two counts at longer k

k = 15 is short for a two-class alphabet. These runs use the smallest k at which some possible k-mer
is missing from the human proteome, from Swiss-Prot and from UniRef50 (the smallest nullomer
size): the three k of each alphabet, in that order. `protein20` has only the UniRef50 one. The fits use
up to 5,000 database sequences (all 4,362 in E. coli) and `--ka-reference-shuffles 5`, against 200 and
the default for the table above. So a difference between the two tables can come from k or from the
larger fit. The columns are the same. Yeast was not searched at the UniRef50 sizes of the `hp_` alphabets, and
`gbmr4` was not rerun, since its UniRef50 size is the k = 10 above.

| alphabet | k | E. coli, E ≤ 10 | E. coli, E ≤ 0.1 | yeast, E ≤ 10 | yeast, E ≤ 0.1 | above 1.25, E. coli | above 1.25, yeast |
|---|---|---|---|---|---|---|---|
| protein20 | 6 | 0.04, 0.04 | 0.59, 0.59 | 0.05, 0.05 | 0.00, 0.00 | 3, 2 | 4, 4 |
| hp_kyte_doolittle2 | 18 | 0.41, 0.68 | 0.17, 0.84 | 0.28, 0.92 | 0.17, 1.51 | 0, 1 | 0, 6 |
| hp_kyte_doolittle2 | 20 | 0.43, 0.59 | 0.08, 0.92 | 0.35, 0.75 | 0.08, 1.26 | 0, 0 | 0, 3 |
| hp_kyte_doolittle2 | 26 | 0.08, 0.08 | 0.25, 0.42 | not run | not run | 1, 0 | not run |
| hp_lehninger2 | 19 | 0.52, 0.75 | 0.08, 1.01 | 0.44, 0.65 | 1.43, 1.85 | 1, 2 | 1, 2 |
| hp_lehninger2 | 23 | 0.27, 0.29 | 0.08, 0.84 | 0.42, 0.47 | 1.51, 1.93 | 0, 0 | 1, 1 |
| hp_lehninger2 | 29 | 0.01, 0.01 | 0.42, 0.42 | not run | not run | 0, 0 | not run |
| hp_lehninger_c_nonpolar2 | 20 | 0.48, 0.68 | 0.08, 0.76 | 0.43, 0.65 | 1.51, 2.27 | 0, 0 | 1, 2 |
| hp_lehninger_c_nonpolar2 | 22 | 0.43, 0.48 | 0.17, 0.84 | 0.45, 0.56 | 1.85, 2.27 | 0, 1 | 1, 2 |
| hp_lehninger_c_nonpolar2 | 29 | 0.01, 0.01 | 0.42, 0.42 | not run | not run | 0, 0 | not run |
| hp_pbotc_1st_ed2 | 19 | 0.47, 0.63 | 0.25, 0.92 | 0.45, 0.72 | 0.25, 0.84 | 0, 0 | 0, 1 |
| hp_pbotc_1st_ed2 | 22 | 0.39, 0.42 | 0.59, 0.76 | 0.45, 0.57 | 0.08, 0.76 | 0, 0 | 0, 0 |
| hp_pbotc_1st_ed2 | 29 | 0.00, 0.00 | 0.17, 0.17 | not run | not run | 0, 0 | not run |
| hp_thomas_dill2 | 18 | 0.42, 0.62 | 0.34, 0.59 | 0.30, 0.66 | 0.00, 1.43 | 0, 0 | 0, 3 |
| hp_thomas_dill2 | 21 | 0.45, 0.54 | 0.25, 0.50 | 0.33, 0.56 | 0.17, 0.92 | 0, 0 | 0, 2 |
| hp_thomas_dill2 | 27 | 0.01, 0.01 | 0.17, 0.17 | not run | not run | 0, 0 | not run |
| hp_thomas_dill_no_c2 | 18 | 0.38, 0.59 | 0.25, 0.76 | 0.33, 0.76 | 0.00, 1.43 | 0, 0 | 1, 4 |
| hp_thomas_dill_no_c2 | 21 | 0.44, 0.53 | 0.34, 1.01 | 0.36, 0.58 | 0.08, 0.76 | 0, 0 | 0, 2 |
| hp_thomas_dill_no_c2 | 27 | 0.02, 0.02 | 0.08, 0.08 | not run | not run | 0, 0 | not run |

- **On E. coli few readings overshoot.** In the `hp_` alphabets 2 of 1,350 are above 1.25 with
  `residues` and 4 with `score-length`.
- **On yeast `score-length` still overshoots.** 5 of 720 readings are above 1.25 with `residues` and 28
  with `score-length`, the highest 2.27. Of those 28, 27 are queries under 150 residues and 25 are at
  E ≤ 0.1, where such a group should hold 11.9 pairs.
- **At the UniRef50 sizes the two counts differ by at most 0.05 at E ≤ 10**, where queries under 150
  residues find 0.00 to 0.13 of the pairs promised. At E ≤ 0.1 they differ by up to 0.62, in a group
  with 9 and 5 pairs.

The defaults were not changed after these runs. By the same rule on E. coli, `hp_lehninger2` at
k = 29, `hp_lehninger_c_nonpolar2` at k = 20 and 29 and `hp_pbotc_1st_ed2` at k = 19 would take
`score-length`, and `protein20` at k = 6, `hp_thomas_dill2` at k = 21 and 27 and `hp_thomas_dill_no_c2`
at k = 27 would take `residues` ([human and Swiss-Prot sizes](ka_area/ksizes/choice.csv),
[UniRef50 sizes](ka_area/ksizes_uniref50/choice.csv)).

![Chance pairs found over expected for queries under 150 residues at longer k-mer sizes](images/ka_area_ksizes_short_queries.png)

Queries under 150 residues at the human and Swiss-Prot sizes, and `protein20` at k = 6. Orange counts
every position, blue is `score-length`. A grey cross marks a group in which no pair was found. The
classes are as in the first figure.

`scripts/evalue_check/` has the searches, the counts and the figures' script;
[docs/ka_area/](ka_area/) has every number, for E. coli and yeast.

## What the calibration queries are: `--ka-null`

The fit can be run on the database sequences as they are (the default), or on three kinds
of scrambled sequence. The scrambled kinds check the fitting code and show what each kind
of sequence structure does to the constants.

![Every null against every database](images/ka_fit_grid_nulls_by_database.png)

Rows: what the 200 calibration queries are. Columns: the databases. Each null has two
rows, regions per bin (what is fitted) and the same regions summed.

r_database by null and database (1.00 = the closed form is right as it stands):

| calibration queries are | SCOPe40 | Swiss-Prot sample | UniRef50 sample |
|---|---|---|---|
| `database`: the sequences as they are | 0.947 | 0.883 | 0.810 |
| `shuffled-dipeptide`: shuffled, neighbouring pairs kept | 1.038 | 0.946 | 0.879 |
| `shuffled`: shuffled | 1.037 | 0.986 | 0.865 |
| `reversed`: read back to front | 1.036 | 0.855 | 0.788 |

On SCOPe40 the three scrambled nulls agree with each other and give 1.04: the closed form
holds for scrambled domains, which checks the fitting code. Real domains give 0.95. On
Swiss-Prot a plain shuffle gives 0.99, and keeping neighbouring pairs pulls the value to
0.95: hydrophobic runs alone account for about two fifths of the gap between scrambled and
real ((0.986 − 0.946) / (0.986 − 0.883) = 0.39). On the UniRef50 sample a plain shuffle
already gives 0.87, so there the two shuffles differ little. Reversed sequences give
nearly the same value as real ones (within 3%), and their curve bends upward from x = 15.5
on the Swiss-Prot sample and x = 13 on UniRef50: a helix or a strand reads nearly the same backwards in a
two-class alphabet, so reversed proteins still match their forward paralogs. That is why
`reversed` is a check and not a null to fit on in this alphabet.

| | `database` (default) | `shuffled-dipeptide` | `shuffled` | `reversed` |
|---|---|---|---|---|
| keeps | everything real | composition and run lengths | composition | composition, runs, periodicity |
| loses | nothing; related pairs are cut off where the curve rises above the reference | periodicity | runs and periodicity | which residue sits where; in a two-class alphabet the pattern of a helix or strand survives reversal |
| use it for | the E-values | the reference the `database` fit stops against | checking that the code reproduces the theory | checking the leak on your data |

### Why the E-values are fitted on real sequences

A fit on shuffled sequences would make kmerseek too permissive: it would call unrelated
proteins significant. The bins the `database` fit uses lie below the score where relatives
begin, so the regions in them come from unrelated real proteins. Those proteins share
hydrophobic runs and the repeat of a helix or a strand, so they produce more high-scoring
regions than shuffled copies of themselves do. A line fitted to shuffled copies falls
faster (r_database 0.946 instead of 0.883 on the Swiss-Prot sample), predicts fewer chance
regions than unrelated real proteins actually give, and so reports every hit with an
E-value that is too small.

![E-value against region score for fits on real, dipeptide-shuffled and shuffled Swiss-Prot sequences](images/evalue_by_null_swissprot.png)

E = K × m × n × e^(−r_database × x) for a 200-residue query against all of Swiss-Prot
(n = 209 M residues), with r_database and K fitted on the 15,000-sequence sample three
ways. Drawn by `scripts/plot_evalue_by_null.py`.

| region score x | E, `database` fit | E, `shuffled-dipeptide` fit | how much smaller |
|---|---|---|---|
| 15 | 1,310 | 660 | 2.0 × |
| 20 | 16 | 5.8 | 2.7 × |
| 25 | 0.19 | 0.052 | 3.7 × |

The gap grows with the score, so it is widest where hits are called. At a cutoff of
E = 0.01, the dipeptide-shuffled fit lets through regions from x = 26.7; the `database`
fit gives a region at x = 26.7 an E-value of 0.041, four times the cutoff, and needs
x = 28.3 to reach 0.01. A plain shuffle is further off still (x = 26.4). This is why
`shuffled-dipeptide` is the default reference, the set that decides where the fit stops,
and not the default `--ka-null`.

## Chaining: `--chain-max-gap`, `--chain-max-shift`

Two extended regions on one diagonal separated by a stretch the give-up margin would not
cross are one alignment with a bad patch in it. `--chain-max-gap G --chain-max-shift D`
joins regions that follow each other on both sequences, at most G residues apart on the
query and each within D diagonals of the chain's first region, into one region scored with the Karlin and
Altschul (1993) statistic for a sum of scores: each member's score in nats, less the
size of the search, is λ S_i − ln(K m n_t), and the chance that r such scores add up to
at least t is about e^(−t) t^(r−1) / (r! (r−1)!). That chance times the number of
targets is the chain's `region_ka_evalue`. Its `region_ka_bits` is (ln(m n_t) − ln P) / ln 2,
which for a chain of one member is the single region's (λ S − ln K) / ln 2, so the two
kinds of row rank on one scale. `region_n_chained` counts the members. On SCOPe40 domains chaining barely moves ranking;
its purpose is region transfer in the QfO benchmark, where a call has to cover half a
domain to carry its label and one gapless run rarely does. A chain whose E-value would be
higher than its strongest member's is not made: its end member with the lower score becomes its
own row and the rest is chained again, together with the regions after it. With
r members the sum statistic charges ln(r! (r−1)!) − (r−1) ln t for the number of regions,
so a weak member can cost more than its score adds. A region whose own Pr(same) is too high for a
positive λ (2/3 or more at mismatch penalty 2) never joins. The chance above is the form for a large sum t. For a small sum it is far
too small: with two members it falls to 0 as t falls to 0, while the true chance does not
(at t = 0.4 it gives 0.13 against a true 0.25; at t = 0.01, 0.005 against 0.26, from 4
million random draws in which every member's own term, λ S − ln(K m n_t), is above 0, as it
must be to join), and it is largest at t = r − 1, so below that a stronger chain gets a higher
chance than a weaker one. So chains of weak members get E-values that are much too low. The
largest the chance can be is 0.18 for two members, 0.045 for three, 0.0093 for four and
0.0016 for five, so in a database of N targets every chain of r members has E <= 10 when N is
at most 54, 221, 1,071 or 6,142 for r = 2 to 5. In the 25-protein test database every
two-member chain has E <= 4.6. In the release 0.6.1 check
(25 BCL-2-like proteins against 525 targets) no such chain reached E <= 10: a two-member chain
needs a summed score below about 0.04 for that, and the weakest chain had 0.15
([the check](release-0.6.1/check.md)). In a larger database the summed score needed is smaller
still.
Correcting it changes chained E-values and is left for its own change.

## Limits

`--ka-area score-length` does not suit a database of short peptides. ℓ(x) follows a rising line above
the measured scores, so for the best hits it can pass the length of every database sequence. The whole
database then counts as one place: 100,000 peptides of 30 residues have 100,000 places at ℓ(x) = 30
and one at 31, and E falls 100,000-fold. Such E-values are far too low. Use `--ka-area residues` there.

One r_database and K per index describe a typical query. A query rich in membrane
segments has a positive expected score against every other membrane protein; its λ_pair
is 0 (no significance) and the fit puts it at x = 0, but nothing rescues it. Masking long
hydrophobic runs (what BLAST's SEG filter does for low-complexity stretches) or a
per-query fit at search time is a separate change.

## References

- Karlin S, Altschul SF (1990). Methods for assessing the statistical significance of
  molecular sequence features by using general scoring schemes. PNAS 87:2264-2268.
  λ and K for ungapped local alignment; the E-value formula.
- Karlin S, Altschul SF (1993). Applications and statistics for multiple high-scoring
  segments in molecular sequences. PNAS 90:5873-5877. The statistic for a sum of region
  scores, used by chaining.
- Altschul SF, Gish W, Miller W, Myers EW, Lipman DJ (1990). Basic local alignment search
  tool. J Mol Biol 215:403-410. Seed, ungapped extension, E-value.
- Altschul SF, Madden TL, Schäffer AA, Zhang J, Zhang Z, Miller W, Lipman DJ (1997).
  Gapped BLAST and PSI-BLAST. Nucleic Acids Res 25:3389-3402. The give-up margin.
- Schäffer AA, Aravind L, Madden TL, Shavirin S, Spouge JL, Wolf YI, Koonin EV,
  Altschul SF (2001). Improving the accuracy of PSI-BLAST protein database searches with
  composition-based statistics and other refinements. Nucleic Acids Res 29:2994-3005.
  λ from the pair's own composition.
- Altschul SF, Gish W (1996). Local alignment statistics. Methods Enzymol 266:460-480.
  Fitting λ and K from the score distribution.
- Pearson WR (1998). Empirical statistical estimates for sequence similarity searches.
  J Mol Biol 276:71-84. Fitting on the real database without labels.
- Altschul SF, Erickson BW (1985). Significance of nucleotide sequence alignments: a
  method for random sequence permutation that preserves dinucleotide and codon usage.
  Mol Biol Evol 2:526-538. The dipeptide-preserving shuffle.
- Kandel D, Matias Y, Unger R, Winkler P (1996). Shuffling biological sequences.
  Discrete Applied Mathematics 71:171-185. Sampling the shuffle as a random Eulerian path.
- Altschul SF. The statistics of sequence similarity scores. NCBI BLAST tutorial.
  https://www.ncbi.nlm.nih.gov/BLAST/tutorial/Altschul-1.html
