# How a region gets an E-value

`kmerseek search` scores every extended region the way BLAST
scores an ungapped alignment, and reports the result in two CSV columns: `region_ka_evalue`,
the number of regions at least this good expected between an unrelated query and the
whole database (smaller is better), and `region_ka_bits`, the same evidence on BLAST's
bit scale (larger is better). A region that was not extended, whose own `u` gives no
positive λ, or that was searched with no K has an empty `region_ka_evalue`, and is ranked
by `region_run_evalue` times (1 − u) / ln(1 / u) instead (`region_evalue`, source
`run_step`). With a K computed from the database's composition, `region_evalue` is
`region_ka_evalue` times (1 − e^(−λ)) / λ (source `ka_step`, [below](#when-the-line-is-not-used-too-few-raw-scores)).
u is the row's `region_pr_same`: the chance that a query position and a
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
230). Every benchmark and every fitted constant below is at k = 12: the longest seed that
about half of the true pairs at 20-30% identity still share.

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

## r_database and K: two numbers per index, set when it is built

The λ_pair equation assumes each residue is drawn like a weighted coin flip with no
memory of the residue before it. Real proteins have memory: a hydrophobic residue is more
often followed by another (membrane segments, cores), and helices and strands repeat
with a period. So real sequences may reach a given score more easily than coin flips
would, and the E-value needs two corrections that the closed form cannot give (an alphabet with
too few raw scores to measure them goes without: [below](#when-the-line-is-not-used-too-few-raw-scores)):

- `r_database`: the factor by which real sequences in this database change the value of a
  point. 1.00 means the equation is right as it stands. 0.947 (SCOPe40) means one point is
  worth 5% fewer nats than the equation says: the BCL2/CED9 region above is worth
  0.481 × 0.947 × 40 = 18.2 nats and its E-value is e^(19.2 − 18.2) = 2.8× larger than
  under independence. 0.85 (Swiss-Prot) makes it 16.3 nats and the E-value 19× larger.
- `K`: the fraction of the m × n cells of the comparison that can start a region. Cells
  next to each other on one diagonal belong to the same run of agreement, and a region only
  exists where an exact seed matched, so K is well under 1: 0.020 on SCOPe40, 0.014 to
  0.018 on Swiss-Prot, 0.011 on UniRef50, all at `hp_thomas_dill2` k = 12, C = 2.

Both are fitted by `kmerseek index` (or computed, for an alphabet with too few raw scores to
fit a line to: [below](#when-the-line-is-not-used-too-few-raw-scores)) and stored in the index under their C and X, made
with the index's `--pr-same-from` value, since every region's Pr(same) depends on it. A
search with the same pair and the same `--pr-same-from` reads them back; a search with
another pair first fits its own on `--ka-queries` database sequences, or computes it. A search with
another `--pr-same-from` still extends at the stored C and X but does not use the stored
K: it fits or computes its own, or takes `--ka-k`. When there is no fit and no `--ka-k`, the search
still extends every region, but leaves `region_ka_bits` and `region_ka_evalue` empty and
reports `region_run_evalue` × (1 − u) / ln(1 / u) as `region_evalue`; the
search log says why there is no fit.

`--ka-k` alone keeps the closed-form λ (r_database 1). `--ka-k` with `--ka-r-database` is a
whole fit given by hand, such as the one another index stored: copy `k` and `r_database`
from that index's `kmerseek index --ka-survival-out` CSV. A fit holds only for the
mismatch penalty C, give-up margin X and `--pr-same-from` value it was made with, which
the CSV's `mismatch_penalty`, `xdrop` and `pr_same_from` columns give, so search with the
same `--extend-mismatch-penalty`, `--extend-xdrop` and `--pr-same-from`; nothing checks
this. If two indexes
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

What these `hp_thomas_dill2` fits mean for a hit, for a 200-residue query:

| database | E at x = 15 | E at x = 20 | E at x = 25 |
|---|---|---|---|
| SCOPe40 (n = 2.8 M) | 7.8 | 0.068 | 6.0e-4 |
| Swiss-Prot, full (n = 209 M, 60,000-sample fit) | 1.7e3 | 25 | 0.36 |

### When the line is not used: too few raw scores

The line is read off up to 8 bins of half a nat, 4 nats in all. A nat is the unit of score times λ:
one nat more makes an E-value e = 2.7 times lower. A raw score S is a whole number,
and one unit of it is worth λ nats, so for ordinary pairs only a few places in 4 nats can hold a
region. How many depends on the alphabet:

```
N_scores = 8 × 0.5 / λ_database
```

λ_database is λ at the database's own chance match rate u. N_scores does not depend on k, or on
how many bins one fit ends up with. On *E. coli* K-12 it is 8.7 under `hp_lehninger2` (u 0.507),
5.1 under `gbmr4` (0.403) and 1.4 under `protein20` (0.061).

![Regions per bin and the two lines, hp_lehninger2 at k=19 and protein20 at k=6 on E. coli](images/ka_fit_bins_ecoli_hp_k19_protein20_k6.png)

Under `hp_lehninger2` the regions fall on the line. Under `protein20` they come in clumps 2.8 nats
apart, one per raw score, and a line through six bins between two clumps is nearly flat:
r_database 0.14. `scripts/plot_fit_bins.py` draws it from the two curves in
`docs/images/ka_fit_curves/`.

The other way is to compute K from the database's amino acid make-up, with no line. This page calls
that the closed form. `kmerseek index` and `kmerseek calibrate` choose with `--ka-constants`:

| value | K and r_database |
|---|---|
| `auto` | the closed form when N_scores is below 4, the fitted line otherwise |
| `fitted` | the fitted line, however few raw scores it spans |
| `closed-form` | K = (u e^λ − 2 (1 − u) e^(−2λ)) (1 − e^(−λ)) at C = 2, with u and λ the database's (Karlin & Altschul 1990), and r_database 1 |

The limit of four is a choice: a line needs two points, and four leave two more to show that it
does not hold. A fit is accepted on four bins or more for the same reason (`MIN_FIT_POINTS`). At
C = 2 the border is u = 0.335. Without the flag an index does not simply get `auto`: seven
alphabets with few raw scores have `fitted` as their default ([below](#which-alphabets-keep-the-line)).
The defaults are set in one place, `calibration_defaults` in `src/rust/evalue.rs`.

The closed form assumes residues drawn independently and no seed. It needs a whole-number C and
a positive λ; where it does not exist, the fitted line is kept with a warning. The index log and
the search log name the one in use, here as the index log prints them (the search log has the numbers
on the line above):

```
K and r_database: closed form (1.4 raw scores in a full 4-nat fit window, fewer than 4): K 0.9286, r_database 1
K and r_database: fitted (8.7 raw scores in a full 4-nat fit window)
```

With the closed form, the `--ka-survival-out` CSV still holds the calibration curve. Its `k`,
`r_database` and `fitted_n_regions_at_least` columns are the closed form's, `in_fit` marks the bins
of the line that is not used (none, when no line could be fitted), and the last column,
`constants_source`, says `closed-form`. A CSV without that column, like
those in `docs/images/ka_fit_curves/`, was written before it existed, and its K is from a line.

The index remembers the last choice made for it, also when no line could be fitted. An index made
by kmerseek 0.6.1 or earlier does not have it and reads as `fitted`, with its K and r_database
unchanged; run `kmerseek calibrate` on it to get the closed form. kmerseek 0.6.1 can search an index made by
this version. It uses the stored K, and may print a warning about a fit with too few bins, which
does not apply to the closed form.

A search at another mismatch penalty, give-up margin or `--pr-same-from`, and `kmerseek calibrate`
without `--ka-constants`, make the choice the index remembers, or the alphabet's default when it
stores none. The closed form needs no calibration search, so such a search starts at once.

**The factor for whole raw scores.** A raw score is a whole number, so an E-value jumps from one score
to the next, 16-fold under `protein20`, and few pairs have an E-value just below a cutoff. Left as it
is, a right E-value then finds fewer chance pairs at a cutoff than it promises. With the closed form
kmerseek corrects for this, as it does for an exact run
([README](../README.md#one-cutoff-across-alphabets)):

```
region_evalue = region_ka_evalue × (1 − e^(−λ)) / λ
```

λ is the region's own. The factor is 0.34 at λ = 2.79 (`protein20` on *E. coli*) and 0.54 at 1.40
(`dayhoff6`). `region_evalue_source` says `ka_step`; `region_ka_evalue` and `region_ka_bits` keep the
plain value. For the six alphabets that use the closed form by default, the chance pairs found over
those promised (810 readings, described [below](#which-alphabets-keep-the-line)) change like this:

| | half of the readings lie in | middle | above 1.25 | highest |
|---|---|---|---|---|
| without the factor | 0.20 to 0.33 | 0.27 | 0 | 0.86 |
| with it | 0.52 to 0.84 | 0.68 | 20 | 1.69 |

794 of the 810 are closer to 1 with it. 13 of the 20 above 1.25 are under `protein20`. Both sets are in
`table5_whole_number_correction.tsv`. On 125 ribonucleases (`protein20`, k=5) a match with the same
ends as in kmerseek 0.6.1, which scored it as an exact run, keeps its E-value: 0.97 to 1.08 times.

Not corrected: a fitted line, since whether its K already holds the step has not been measured; a K
given with `--ka-k`; and a chain of regions (`ka_chain`), whose score is a sum. A chain is made only
when its E-value is no higher than its strongest member's corrected one:

![Two regions at twice the chain's E-value are chained without the factor and kept apart with it](images/chain_vs_corrected_member_evalue_made_up_hp_pattern.png)

Drawn by `scripts/plot_chain_vs_corrected_member.py`.

Two limits of the closed form:

- **`--scaled` above 1.** Sampling k-mers misses regions, and the closed form does not know of them.
  Most of the loss comes from the search's default `--min-shared-kmers 2`. The table has the chance
  pairs found over promised for shuffled yeast proteins under `protein20` at k=5 on *E. coli*. The
  line is no way out: at 5 it finds even fewer with the default `--min-shared-kmers`. Use `--scaled 1`; both logs
  warn otherwise.

  | `--scaled` | `--min-shared-kmers` | closed form, E ≤ 10 | closed form, E ≤ 1 | line, E ≤ 10 | line, E ≤ 1 |
  |---|---|---|---|---|---|
  | 1 | 2 (default) | 0.92 | 0.91 | 0.75 | 0.16 |
  | 1 | 1 | 0.94 | 0.92 | 1.05 | 0.16 |
  | 5 | 2 (default) | 0.05 | 0.12 | 0.04 | 0.00 |
  | 5 | 1 | 0.35 | 0.47 | 0.62 | 0.02 |
  | 10 | 2 (default) | 0.01 | 0.03 | 0.01 | 0.00 |
  | 10 | 1 | 0.18 | 0.27 | 0.61 | 0.01 |

- **`--pr-same-from`.** It was measured only with the default, `region-length-scaled`. The logs note
  any other rule.

#### Which alphabets keep the line

The rule by count does not suit every alphabet, so each one below was indexed both ways and
searched with shuffled, random, reversed and real proteins of the other species. Of the real
proteins, only pairs that share no Pfam, InterPro, PANTHER, eggNOG or OrthoDB identifier were
counted (`real unannotated` in the tables). These are the unrelated pairs: any hit between them is
taken to be chance, though a few may be true relatives that no database lists. The pairs found were
divided by the pairs the E-values promise, at E ≤ 10, 1 or 0.1. That ratio is called a reading here. 1
is right; above 1 the E-values are too low, and a reading above 1.25 fails. The k-mer size of each alphabet is the smallest k at which some possible
k-mer is absent from UniRef50; `hp_lehninger2` was also measured at 19 and 23, the same size for the
human proteome and for Swiss-Prot.

![Unrelated pairs found over expected with the line and with the closed form, for every alphabet measured](images/closed_form_k_found_over_expected_ecoli_yeast.png)

One dot is one kind of unrelated query, one cutoff (E ≤ 10, 1 or 0.1) and one query-length group.
A cross is the same where `--ka-constants fitted` found too few regions to fit a line, so regions
stayed exact runs: `hp_lehninger2` at k=29, and `protein20` with random proteins on a random database.
The choice was made on *E. coli*, before the closed form had its factor for whole raw scores. Yeast was
searched once after it and changed nothing. The factor changed no choice either; the numbers below
are with it.

The choice follows two rules:

1. An alphabet whose closed form fails a control keeps the line. The control searches random
   proteins against random proteins and counts the pairs at three raw scores. It passes when
   the pairs found are 0.8 to 1.25 times those the closed form promises. With 551 random queries,
   `protein20` misses it at the highest score, 1.54, on 4 pairs where 2.6 were promised. With 24
   times more queries all six alphabets on the closed form pass, at 0.86 to 0.96.
2. Otherwise a line with a reading above 1.25 is not used, and if neither has one, the one closer to
   1 is.

`dayhoff6` is an exception to rule 2. Its closed form just passes the control, at 0.80 to 0.83, and its
line has a reading of 1.34, so the rules point to the closed form. It keeps the line. The closed form
is not clearly better: it reads above 1.25 too, 1.29 on *E. coli* and 1.85 on yeast. On *E. coli* the
line is closer to 1 in 56 groups and the closed form in 9; on yeast it is 14 against 46.

| alphabet (k) | default | why |
|---|---|---|
| `protein20` (6) | `auto`, which gives the closed form | the line is mostly at 0 and at most 0.10 |
| `massspec18` (6) | `auto`, which gives the closed form | the closed form is closer to 1, and at k=5 the line reads up to 7.18 |
| `uniprot18` (6) | `auto`, which gives the closed form | the line is mostly near 0 |
| `hsdm17`, `wass14`, `mmseqs12` (all 6) | `auto`, which gives the closed form | the line reads up to 1.54, 1.45 and 2.31 on *E. coli* |
| `sdm12` (6) | `fitted` | neither is above 1.25, and the line is closer to 1 on *E. coli* |
| `funcgroups8` (8) | `fitted` | the closed form fails the control: 0.77 to 0.86 |
| `dayhoff6` (8) | `fitted` | the exception above |
| `aro_hyd_arg_chg_pol5` (9), `wwmj5` (11), `aro_hyd_chg_pol4` (11) | `fitted` | the closed form fails the control: 0.57 to 0.76 |
| `gbmr4` (10) | `auto`, which gives the line | enough raw scores, and the closed form fails the control: 0.70 to 0.82 |
| `polarity4` (12) | `fitted` | the closed form fails the control: 0.43 to 0.45. **The line misses real matches, below** |
| `hp_lehninger2` (19, 23, 29) | `auto`, which gives the line | enough raw scores, and at 29 the closed form fails the control: 0.01. At 29 no line could be fitted here |
| every other alphabet | `auto` | not measured |

For the six alphabets on the closed form, 20 of the 810 readings are above 1.25, up to 1.69. With
`--ka-constants fitted` 29 are, up to 2.31: 23 from a line and 6 from the exact runs of `protein20`. The
closed form is also steadier: half of its readings lie between 0.52 and 0.84, half of the others
between 0.02 and 0.63. It is closer to 1 in most groups on both databases, except for `mmseqs12` on
*E. coli*, where the line is closer in 50 groups and the closed form in 21.

What to know about single alphabets:

- `polarity4`: the line is far too cautious on real proteomes. Its middle reading with shuffled,
  reversed and unannotated queries is 0.00 on both databases, so real matches can be lost.
  `--ka-constants closed-form` gives 1.02 and 0.94 there, but fails the control, and 44 of its 135
  readings are above 1.25, up to 3.54.
- `massspec18`: at k=6 the line reads up to 1.21 on *E. coli* and 1.38 on yeast, at k=5 up to 5.12 and
  7.18. One default covers every k. The closed form reads at most 1.29 at both.
- `sdm12`: on yeast it is the closed form that is closer to 1, in 44 groups against 15.
- `gbmr4`: do not use the closed form. 127 of its 135 readings are above 1.25, up to 8.00.
- The line reads above 1.25 in some group for `funcgroups8` (up to 1.78), `dayhoff6` (1.34),
  `aro_hyd_arg_chg_pol5` (1.46), `wwmj5` (1.69), `gbmr4` (2.56), `polarity4` (1.31) and `hp_lehninger2`
  (1.51 at k=23).
- `hp_lehninger2` at k=29: 200 proteins of a bacterium or yeast give too few regions to fit a line,
  so regions stay exact runs. Calibrate on more proteins (`--ka-queries`) or a larger database.

The numbers are in `docs/validation/closed_form_k/` (`why.tsv` has every reading, `table3_*` the
control, `table4_scaled_and_k5.tsv` those with `--scaled` and at k=5). In `scripts/evalue_check`,
`make_tables.py` writes `table1.tsv` and `why.tsv`, `make_alphabet_tables.py` tables 2 and 3, and
`make_correction_tables.py` tables 4 and 5.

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
