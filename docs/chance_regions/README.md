# What chance alone produces on one diagonal

Two unrelated sequences agree at some positions by chance. Lined up without gaps at one
fixed offset, they form a *diagonal*. Search starts from a *seed*, k matches in a row on a
diagonal, and extends it in both directions, adding 1 for a match and taking 2 for a
mismatch. The extension stops when the score has fallen more than the *give-up margin*
(`--extend-xdrop`, 8 by default) below its best. [How kmerseek computes
E-values](../evalue.md) explains the search itself.

This page gives the probability theory for how high a chance region scores, how often it
holds a seed, and what the give-up margin does to high scores. The code is
`src/rust/chance_regions.rs`. Nothing in `kmerseek search` or `kmerseek index` calls it: it
is a reference to compare simulations and real searches with.

![Four panels: a walk whose seed is completed after the score is reached; lambda against match probability with 24 alphabets; seed probability against k; increase in lambda against the score drop at which the extension stops](chance_regions_ecoli.png)

## The model

Each aligned position matches with probability `u`, independently of the others. A match
scores +1 and a mismatch −2. An excursion starts when the score rises from 0 to 1 and ends
when it is back at 0 or below. `u` must be above 0 and below 2/3. From 2/3 up the score does
not drift down, no positive λ exists, and `ChanceWalk::new` returns an error.

| Quantity | Meaning | Equation |
|---|---|---|
| λ | one more point makes a chance region e^λ times rarer | u e^λ + (1−u) e^(−2λ) = 1 |
| K | the constant in E = K m n e^(−λS), the number of chance regions scoring S or more expected between m query and n database residues, when no seed is needed | (1−u)(1−x³)(3u/x − 2), x = e^(−λ) |
| seed probability | of the excursions that reach score S, the share that hold k matches in a row and are at S or above when that run is completed or later | below |
| λ with a stop at drop D | λ for the score gained on one side of a seed | −ln(chance of a new best score before a drop of D) |

K is not a new formula. It equals `evalue::karlin_altschul_k_theory(u, 2.0)`, which kmerseek
already has, because (1−u)(1−x³) = 1 − x.

For the seed probability, let h(w) be the chance of reaching S from score w before the
excursion ends, and g(w) the chance of success from score w just after a mismatch:

    g(w) = u^k h(w + k) + (1−u) [ g(w−2) + u g(w−1) + ... + u^(k−1) g(w+k−3) ],   g(w ≤ 0) = 0

The right side at w = 0, divided by the chance u h(1) of reaching S, is the seed
probability. The equations are solved up to a highest score, once counting everything above
it as "no seed" and once as "seed". That gives a lower and an upper bound, and the highest
score is raised until they agree to 1 part in 10⁹.

## Results

- At u = 0.5, λ = 0.48121 and K = 0.16312.
- At u = 0.5 and score 30, 18.5% of chance regions hold a seed of 18 and 4.7% one of 23.
- By default search asks for 2 shared k-mers per protein pair (`--min-shared-kmers`). One
  run of k + 1 matches gives two, so for a region that has to pass on its own, read the
  curve at k + 1: 14.2% instead of 18.5% at k = 18.
- These shares are an upper limit on what search finds, because the give-up margin cuts some
  regions short before they reach the score. For a seed of 18 it takes 18.5% down to 17.5% at
  u = 0.5, 20.2% to 14.8% at 0.55, and 27.4% to 4.7% at 0.6
  (`the_give_up_margin_loses_regions`, from random walks).
- Following a walk only until it first reaches S misses seeds. For k = 5, S = 6 and u = 0.5
  it gives 85.9% where the answer is 93.1% (panel a shows such a walk).
- Search stops when `best - score > 8.0`. Scores are whole numbers here, so that is a drop
  of 9, not 8. On one side of a seed this raises λ by 0.9% at u = 0.5, 3.8% at 0.55 and
  17.2% at 0.6.
- With the amino acid frequencies of the *E. coli* proteins, 23 of 24 alphabets have a
  positive λ. cys2 has u = 0.977 and none (`alphabets.tsv`).

## How short can a region be?

![Two panels: mismatches allowed against region length at 18 bits for four alphabets; shortest region against the bits needed](short_regions_ecoli.png)

A region that scores S is worth (λS − ln K) / ln 2 bits, and a search of m × n positions
expects m n / 2^bits chance regions that good. Turned around, u gives the score needed for
a number of bits, and a region of L positions can then hold (L − S) / 3 mismatches, rounded
down. Turning a match into a mismatch loses its +1 and costs 2 more, hence the 3.

The figure uses 18 bits, about what an exact run of 18 matches is worth in a two-letter
alphabet, where each match is worth close to 1 bit. The shortest region worth 18 bits has 5
positions in protein20, 9 in dayhoff6, 15 in gbmr4 and 24 in hp_lehninger2. It is 24 and not
18 there because this scoring lets a region hold mismatches, so each point is worth less
(0.66 bits).

A region that search reports is never shorter than k, 10 by default, and always holds a run
of k matches. So 5 and 9 are limits of the scoring, not lengths that a default search shows.
At k = 10 an exact run of 10 is the shortest region, worth 40 bits in protein20 and 21 in
dayhoff6.

18 bits is not a cutoff that kmerseek uses. A query of 250 residues against one protein of 250
expects at most 0.24 chance regions that good. Against the 1,354,168 residues of the *E. coli*
proteins it expects at most about 1,300, and 28.3 bits are needed to expect only one
(`search_size.tsv`). "At most", because scores are whole numbers: the
lowest protein20 score worth 18 bits, 5, is worth 20.2, so protein20 expects 275 and not
1,300. A default search would show almost none of these: it keeps a protein
pair only if its best region has an E-value of 10 or less (`--max-evalue`), about 25 bits
here. These are values of this model, not of the `region_ka_bits` column,
which counts u for each region and corrects for the database.

## What this does not say

- The seed probability ignores the give-up margin: it follows a region however far its score
  drops, as long as it stays above 0. The λ with a stop covers one side of one
  extension. Neither is the score of the whole two-sided search.
- An excursion is not a reported region. Search merges extensions that touch, can chain
  regions (`--chain-max-gap`), and works on sequences that end.
- Every k-mer match is assumed to be kept as a seed. An index built with `--scaled` above 1
  or `--remove-low-complexity`, or a search with `--seg-mask`, keeps only some.
- Real positions are not independent, and two proteins do not have the database's average
  composition. Whether these numbers predict real E-value calibration is still untested.

## How it was checked

The tests in `src/rust/tests/test_chance_regions.rs` do not reuse the equations:

- Every walk is followed position by position until none is left. This gives the same seed
  probability in all 18 cases of panel c, in ten small or extreme cases, in three with u
  within 0.001 of 2/3, and for a score that 1 walk in 10^190 reaches.
- K is also counted: excursions per position, times the chance of reaching a high score.
- Small scores and drops are worked out by hand. The chance of reaching a high score is
  compared with a formula that gives it directly, without going through every score.
- `test_xdrop_walk_survives_a_drop_of_eight_and_stops_at_nine` in `src/rust/search.rs` runs
  the extension code that search uses.

## Redraw

The protein file is only used for amino acid frequencies: here the 4,391 *E. coli* K-12
proteins of the Quest for Orthologs 2020_04 release, `UP000000625_83333.fasta`, SHA-256
`d2703103c23f29528dd676f99fc4877918893440bb20f1d99af9f076998719cb`. B, J, O, U, X and Z are
left out. The figure titles and file names say *E. coli* whatever the file is.

```bash
cargo run --no-default-features --example chance_region_tables -- UP000000625_83333.fasta docs/chance_regions
```

```bash
cargo run --release --example chance-region-figure --manifest-path docs/chance_regions/figure/Cargo.toml -- docs/chance_regions
```
