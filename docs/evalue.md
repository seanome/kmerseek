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

## Why regions are extended at all

An exact run in the encoded alphabet is a seed, not the match. Between remote homologs
the hydrophobic/polar class of aligned residues agrees far above chance per position
(the copy rate, Cohen's κ, is 0.46 at 20-30% identity, twice the 20-letter alphabet's),
but the longest exact HP run between such pairs averages 12 residues, so almost none of them
share an exact 23-mer, the seed length of the exact arm (2024-kmerseek-analysis notebook
230). The SCOPe40, Swiss-Prot and UniRef50 benchmarks and constants below are at k = 12: the
longest seed that about half of the true pairs at 20-30% identity still share.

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
- `K`: the fraction of the m × n cells of the comparison that can start a region. Cells
  next to each other on one diagonal belong to the same run of agreement, and a region only
  exists where an exact seed matched, so K is well under 1: 0.020 on SCOPe40, 0.014 to
  0.018 on Swiss-Prot, 0.011 on UniRef50, all at `hp_thomas_dill2` k = 12, C = 2.

Both are fitted by `kmerseek index` and stored in the index under their C and X, made
with the index's `--pr-same-from` value, since every region's Pr(same) depends on it. A
search with the same pair and the same `--pr-same-from` reads them back; a search with
another pair fits its own on `--ka-queries` database sequences first. A search with
another `--pr-same-from` still extends at the stored C and X but does not use the stored
K: it fits its own, or takes `--ka-k`. When the index stores no fit, a default search keeps
every region an exact run and makes no fit; one given `--extend-mismatch-penalty` or
`--extend-xdrop` extends them and makes its own fit, or takes `--ka-k`. Without a K,
`region_ka_bits` and `region_ka_evalue` are empty and `region_evalue` is
`region_run_evalue` × (1 − u) / ln(1 / u); the search log says why.

`--ka-k` alone keeps the closed-form λ (r_database 1). `--ka-k` with `--ka-r-database` is a
whole fit given by hand, such as the one another index stored: copy `k` and `r_database`
from that index's `kmerseek index --ka-survival-out` CSV. A fit holds only for the
mismatch penalty C, give-up margin X, `--pr-same-from` value and number of shared k-mers it
was made with, which the CSV's `mismatch_penalty`, `xdrop`, `pr_same_from` and
`min_shared_kmers` columns give. A CSV without the last column is from kmerseek 0.6.1 or
earlier, which counted pairs sharing 1. Search with the same `--extend-mismatch-penalty`,
`--extend-xdrop`, `--pr-same-from` and `--min-shared-kmers`; nothing checks this. The fits of
`wwmj5` and `funcgroups8` are the exception: they count pairs sharing 1 and were measured with
searches that need 2. If two indexes
have the same class composition and length distribution, then searched with one fit they
differ only in their size n, and their E-values differ by the factor n₁ / n₂ for the same
score. If their compositions differ, the closed-form λ differs per pair and the ratio is
not n₁ / n₂.

How the fit works:

1. Take 200 sequences from the database itself (`--ka-queries`, `--ka-seed`) and search
   each against the whole index exactly as a user's query would be searched (C = 2, X = 8).
   A pair counts only if it shares at least 2 k-mers, the number a default search needs to
   report it, or 1 for `wwmj5` and `funcgroups8` (`--ka-min-shared-kmers`; see "Which pairs
   the fit counts" below); every other filter is off. Hits of a sequence on its own database
   entry are dropped.
2. For every region of every pair, compute x = λ_pair × S: the region's raw score in the
   pair's own units, in nats, so a region at x = 15 is as rare as e^(−15) under the
   independent-positions model.
3. Count the regions in bins of x half a nat wide and plot ln(count) against x. If the
   model were right the points would fall on a straight line of slope −1, and the line's
   height would give K.
4. Fit a straight line. Minus its slope is r_database. K comes from the height:
   count in the bin at x = K × L × N × (1 − e^(−w)) × e^(−r_database × x), with L the
   residues in the 200 queries, N the residues in the database and w = 0.5 nat the bin
   width (Altschul & Gish 1996; Pearson 1998).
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

(`hp_thomas_dill2` k = 12, C = 2, X = 8, 200 database queries, seed 1.) N is the residues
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

What the numbers mean for a hit, for a 200-residue query:

| database | E at x = 15 | E at x = 20 | E at x = 25 |
|---|---|---|---|
| SCOPe40 (n = 2.8 M) | 7.8 | 0.068 | 6.0e-4 |
| Swiss-Prot, full (n = 209 M, 60,000-sample fit) | 1.7e3 | 25 | 0.36 |

### Which pairs the fit counts: `--ka-min-shared-kmers`

A search reports a pair of proteins only if they share at least `--min-shared-kmers` k-mers,
2 by default. K says how many chance regions to expect, so the fit has to count the same
pairs. `kmerseek index` counts pairs sharing at least 2 k-mers, or 1 for `wwmj5` and
`funcgroups8`. Up to kmerseek 0.6.1 it counted every pair sharing 1. If the index will be
searched with another `--min-shared-kmers`, give `kmerseek index` that number as
`--ka-min-shared-kmers`.

![A pair of ribonucleases sharing one 19-mer, which the fit does not count, and a pair sharing two, which it counts](images/ka_min_shared_kmers_which_pairs_ribonucleases_hp_lehninger2_k19.png)

For example, 200 of 290 human proteins, searched against all 290 with `hp_lehninger2` at
k = 19, find 14,251 regions in pairs sharing at least 1 k-mer and 11,404 in pairs sharing at
least 2. The line through the smaller counts is lower and falls a little less steeply, so K goes
from 0.0024 to 0.0015 and r_database from 0.882 to 0.854.

![Regions in each score bin for 290 human proteins, with the line fitted on pairs sharing at least 1 and at least 2 k-mers](images/ka_min_shared_kmers_fit_290_human_hp_lehninger2_k19.png)

#### How the default was chosen

20 of the 24 alphabets were fitted both ways and searched with shuffled and random proteins,
whose hits are all chance. A search promises E chance pairs per query at E-value E. Dividing
the pairs found by the pairs promised says how right it is: 1 is right, below 1 the E-values are
too high, above 1 too low. The k-mer sizes are those from which UniRef50 no longer holds every
possible k-mer, for example 6 for `protein20`. The two-letter hydrophobic-polar alphabets were
also run at 19, because E. coli's proteins give too few chance regions at 26 to 29. For
`hp_lehninger2` 19 is where the human proteome no longer holds every possible k-mer; for the
others that is 18 to 20.

![Pairs found divided by pairs promised at E ≤ 1 for 20 alphabets, with the fit counting pairs sharing 1 or 2 k-mers](images/ka_min_shared_kmers_found_over_promised_ecoli_yeast.png)

Every point is at E ≤ 1 with all query lengths together, and none is above 1.25, the limit set
for this work (dashed). At the other cutoffs, or at single query lengths, some readings are: see
"Where the default does worse".

The choice was made on E. coli's proteins:

- **2 for every alphabet but two.** The gain is largest for the hydrophobic-polar alphabets:
  `hp_lehninger2` at k = 19 goes from 0.75 to 0.92 of the promise at E ≤ 1. For most alphabets
  of 4 letters or more the two fits differ by 0.05 or less.
- **1 for `wwmj5` and `funcgroups8`.** A fit on 2 found less for most draws of the 200 fitted
  proteins: all three for `wwmj5`, two of three for `funcgroups8`. The case for `funcgroups8` is
  weak. For the third draw a fit on 1 finds nothing at E ≤ 1, as the next table shows.
- **`protein20`, `massspec18` and `uniprot18` at k = 6, and `hp_kyte_doolittle2` at k = 26, get
  closer to 1 for another reason.** Too few pairs share 2 k-mers for a line, so no fit is
  stored, and a default search reports exact runs with their own E-value, which is closer to
  right than the bad fit on 1 (`protein20`: 0.86 against 0.01). Such a search does not extend
  regions past mismatches, so it can miss relatives that an extended search finds.
- `gbmr7`, `hp_lehninger_hpc3` and `hp_pbotc_1st_ed_hpc3` get the same K and r_database on E.
  coli with either number, because nearly every pair shares 2 k-mers.
- `cys2` at k = 12 was not measured: its fit on E. coli did not finish within 90 minutes on 8
  cores.

Fitting 1,000 proteins instead of 200 was tested for `funcgroups8` at k = 8, `gbmr4` at k = 10 and
`hp_lehninger2` at k = 19, on three draws each. The default stays 200. On E. coli `gbmr4` got closer
to right and `funcgroups8` further from it. `hp_lehninger2` got closer at E ≤ 10, the default
`--max-evalue`, and further from it at E ≤ 1 and E ≤ 0.1. On yeast little changed. Three draws are
few, and their averages overlap. See
[`docs/validation/ka_queries`](validation/ka_queries/README.md).

For `funcgroups8` more proteins do not repair the fit on pairs sharing 1 k-mer, its default. On E.
coli and random E. coli together, pairs found over pairs promised was 0.556 from 1 on average with
200 proteins and 0.783 with 1,000. With 200 proteins and pairs sharing 2 it was 0.713, the average
over the three draws in [`readings.tsv`](validation/ka_min_shared_kmers/readings.tsv). Pairs sharing
2 were not fitted on 1,000 proteins.

Only six alphabets were fitted on more than one draw of 200 proteins. Pairs found divided by
pairs promised at E ≤ 1, for shuffled E. coli proteins on E. coli:

| alphabet | k | pairs sharing at least 1 k-mer: three draws | at least 2: three draws | default |
|---|---|---|---|---|
| `wass14` | 6 | 0.61, 0.61, 0.53 | 0.65, 0.64, 0.54 | 2 |
| `funcgroups8` | 8 | 0.60, 0.19, 0.00 | 0.10, 0.09, 0.09 | 1 |
| `dayhoff6` | 8 | 0.64, 0.54, 0.68 | 0.66, 0.54, 0.67 | 2 |
| `wwmj5` | 11 | 0.65, 0.55, 0.70 | 0.00, 0.00, 0.51 | 1 |
| `gbmr4` | 10 | 0.49, not run, not run | 0.50, 0.37, 0.66 | 2 |
| `hp_lehninger2` | 19 | 0.75, 0.69, 0.52 | 0.92, 0.79, 0.75 | 2 |

#### Where the default does worse

Yeast was run once, after the choice. These are all the cases, on either species, where the
default is further from 1 than the other number by more than 0.05. The other number is 1, or 2
for `wwmj5`:

| alphabet, k | shuffled or random proteins on | E ≤ 1: other number | default | E ≤ 10: other number | default |
|---|---|---|---|---|---|
| `protein20`, 5 | yeast | 0.14 | 0.00 | 0.46 | 0.07 |
| `protein20`, 5 | random E. coli | 0.44 | 0.12 | 1.07 | 1.02 |
| `massspec18`, 6 | yeast | 0.31 | 0.00 | 0.42 | 0.15 |
| `uniprot18`, 6 | random yeast | 0.40 | 0.06 | 0.51 | 0.49 |
| `wass14`, 6 | random E. coli | 0.03 | 0.00 | 0.87 | 0.00 |
| `sdm12`, 6 | yeast | 0.28 | 0.22 | 0.42 | 0.33 |
| `wwmj5`, 11 | random yeast | 0.92 | 0.81 | 0.79 | 0.75 |
| `wwmj5`, 11 | random E. coli | 0.89 | 0.90 | 0.74 | 0.62 |
| `wwmj5`, 11 | yeast | 0.34 | 0.29 | 0.58 | 0.50 |
| `polarity4`, 12 | random yeast | 1.00 | 1.11 | 0.91 | 0.99 |
| `hp_kyte_doolittle2`, 26 | yeast | 0.34 | 0.00 | 0.38 | 0.01 |

- The `wass14` row depends on which 200 proteins were fitted. Two other draws give it an
  r_database of 0.93 and 1.00 with either number, and find 1.41 to 1.47 of the promise at
  E ≤ 10, which is too many.
- `protein20` at k = 5, shorter than anyone should search with, gives no clear answer. On random
  yeast the default is the better one (0.21 against 0.02), and on E. coli both find 0.18.
- With real proteins, the default finds more pairs of proteins annotated alike at E ≤ 10 for 27
  of 33 settings on E. coli and fewer for 1. On yeast it finds more for 16 of 24 and fewer for 7.
  Three of those 7 lose more than a fifth: `hp_kyte_doolittle2` at k = 26 (80 to 22 pairs),
  `protein20` at k = 5 (310 to 174) and `massspec18` (308 to 239). These counts are for the first
  draw of 200 fitted proteins and `--scaled 1`.
- Counting by query length too, 80 of 3,915 readings at the defaults are above 1.25, and 22 of
  them only since the default is 2. Most of those 22 are hydrophobic-polar alphabets at
  E ≤ 0.1. The clearest is `hp_pbotc_1st_ed2` at k = 23 with reversed yeast queries, which goes
  from 0.87 to 1.45 (66 to 110 pairs).

These numbers are for `--scaled 1`, which keeps every k-mer. With `--scaled 10` only a tenth of
the k-mers are kept, and it is the kept ones that count. Fewer pairs then share 2, so
the number matters more: `hp_lehninger2` at k = 19 goes from 0.23 to 0.49 at E ≤ 1 and from
0.19 to 0.63 at E ≤ 10. At E ≤ 0.1, 4 of 5 searches move away from 1, on 2 to 16 pairs each.
Only this one alphabet and k was run with `--scaled 10`.

Every reading, by query length too, is in
[`docs/validation/ka_min_shared_kmers`](validation/ka_min_shared_kmers/README.md), except draws 2
and 3 of `gbmr4`, draws 2 and 3 of `funcgroups8` and `hp_lehninger2` on yeast and random yeast, and
the fits on 1,000 proteins, which are in
[`docs/validation/ka_queries`](validation/ka_queries/README.md).

#### Fits that are far off, and searches without a fit

At the defaults some E-values are far too high. At E ≤ 1 less than a quarter of the promise is
found on yeast by the alphabets of 12 letters or more, by `polarity4` at k = 12 and by
`hp_kyte_doolittle2` at k = 26. On E. coli that is so for `polarity4` (0.01) and `protein20` at
k = 5 (0.18). At k = 29 it is also so for `hp_pbotc_1st_ed2` (0.13) and
`hp_lehninger_c_nonpolar2` (0.23), which get no fit there, and for `hp_lehninger2` (0.22), which
gets one only with `--ka-queries 5000`. Read those E-values as a ranking. `--max-evalue` then
drops related proteins too.

`kmerseek index`, `calibrate` and `search` warn when a fit's r_database is under 0.5. Of the 25
such fits measured, none found more than 0.34 of the promise at E ≤ 1 with shuffled or random
proteins. A fit can be as far off without a warning: on yeast `hsdm17`, `wass14` and `mmseqs12`
have an r_database of 0.61 to 0.66 and find 0.02 to 0.06. To check a fit, search again on exact runs
with `--extend-mismatch-penalty 0`, which uses none.

When no line can be fitted, the index stores no fit and its log says so. Leave it so at the
default: a search then keeps exact runs, which need no fit. On E. coli they were closer to right
than a fit on 1 for all four alphabets named above. To extend regions all the same, fit more
sequences with a larger `--ka-queries`. A search given `--extend-mismatch-penalty` tries to make
its own fit.

#### When the search and the fit use different numbers

`kmerseek index` stores the number with the fit and prints it; `kmerseek calibrate` keeps
the stored number unless it is given another. A search that makes its own fit counts pairs
sharing its own `--min-shared-kmers`, 2 by default, or 1 for `wwmj5` and `funcgroups8`. When a
search uses a stored fit made with another number, its log says which way the E-values are likely
off and what to do: search with the index's number, replace the fit with the `kmerseek calibrate`
command it prints, or, for those two alphabets, keep a fit on 1. The command repeats the settings
of the stored fit, except `--ka-reference-shuffles`, which the index does not store: add it if you
used it. The directions hold where a line fits the counts well, as for the hydrophobic-polar
alphabets:

| the search needs | the fit counted pairs sharing | E-values are |
|---|---|---|
| fewer k-mers | more | too low: chance hits look better than they are |
| the same number | the same number | as fitted |
| more k-mers | fewer | too high |

An index made by kmerseek 0.6.1 or earlier stores no number and reads as 1. So does a fit that
0.6.1's `kmerseek calibrate` made on a newer index: the number is stored with the K and
r_database it belongs to and is not used for any other. The other curves and constants on this
page were fitted on pairs sharing 1 k-mer.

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
