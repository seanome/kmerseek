# Random walks against the formulas

[What chance alone produces on one diagonal](README.md) predicts how often a region that
scores high by chance also holds a *seed*, k matches in a row. This page checks that
prediction by drawing random regions and counting. The two agree.

![Five example chance regions as rows of matches and mismatches, one of which holds 20 matches in a row; below, two bars from 0 to 100% with the share that holds a seed, 18.51% predicted and 18.54% counted](simulated_stretches_with_a_seed.png)

Two unrelated proteins can line up well by luck. Such a stretch is a *chance region*, or
region for short. Two amino acids *match* when they are in the same class of the alphabet
used. With two classes, hydrophobic and polar, about half of all positions match by chance;
with all 20 amino acids kept apart it is about 6%.

A search starts from a seed, so it never sees a region without one. The bars are one case:
the chance of a match is 0.5, a seed is 18 matches, and the score is 30 or more. Search uses
k = 10 unless told otherwise. The formula then gives 91.6%, not 18.5%; k = 10 is not
simulated here.

A match adds 1 to the score, a mismatch takes 2, and each position matches with chance `u`.
Two things are counted:

- **Regions with a seed** (panels a and b of the next figure). Follow the score from where
  it rises from 0 to 1 until it is back at 0 or below; the README calls this an *excursion*.
  It is counted as a region if it reaches the score asked for, S. A seed counts only if the
  score is at S or above when its k matches are complete, or later in the same region. S is
  30 at u = 0.5, 42 at 0.55 and 72 at 0.6, so the three curves of panel a are not for the
  same score. Search finds fewer of these regions, for two reasons. It stops extending a seed
  when the score is more than the *give-up margin* below its best, and by default it asks for
  2 shared k-mers per protein pair. The [results](README.md#results) give the size of each.
- **λ on one side of a seed** (panel c of the next figure). λ says how fast high scores get
  rarer: one more point is e^λ times rarer. Here the extension does stop, once its score has
  dropped a set number of points below its best. The default give-up margin is 8 and the drop
  has to be more than that, so search stops at a drop of 9. A drop of 8 is there for
  comparison.

![Three panels: predicted lines and counted circles for the share of regions with a seed; the differences in percent for the 18 cases; the differences in lambda on one side of a seed for six cases](simulated_chance_regions.png)

## Result

| What was counted | Cases | Counted per case | Agrees? | Chance of larger differences | Largest difference |
|---|---|---|---|---|---|
| Share of regions with a seed | 18 | 1,000,000 regions | yes | 0.30 | 2.0 standard errors |
| λ on one side of a seed, stop at drop 8 or 9 | 6 | 2,000,000 sides | yes | 0.48 | 1.7 standard errors |

- At u = 0.5, k = 18 and score 30, 18.54% of the regions hold a seed (standard error 0.04
  points). The prediction is 18.51%.
- The standard errors are 0.16 to 0.45% of the predicted share, and 0.07% of the predicted λ.
- "Agrees" means that chance alone would give larger differences, over all cases of a row
  together (chi-square), at least 1 time in 100. This limit and the number of regions were
  set before the first run.
- The comparison can fail. Counting only seeds that are complete when the region first
  reaches the score, a mistake that is easy to make, gives shares 7 to 12% too low. It is
  rejected, with differences of up to 42 standard errors.
- Small mistakes can pass. If all 18 shares were wrong by 0.36% of their value, the comparison
  would reject them 9 times in 10; at 0.26% only half the time (worked out from the
  chi-square distribution for 18 cases of 1,000,000 regions). Ending a region below 0 instead
  of at 0 changes the shares by at most 0.054% of their value, so the shares cannot tell the
  two rules apart. The share of walks that reach the score can: it would be 24 to 37% higher,
  and the tests check it.

## What this does not say

- The tests of `chance_regions` already follow every possible walk and match the formulas
  far more closely than counting can. What this adds is a second program, which shares no
  code with the formulas and applies the definition of a seed to one region at a time.
- Real positions are not independent, and proteins end. Whether the formulas predict what a
  real search reports is still untested.
- Only one region at a time is drawn. Whole diagonals (two sequences lined up
  at one fixed offset), on which search extends and joins several seeds, are not simulated here, and neither are other values of `u` or k.

## How regions are drawn

`src/rust/chance_simulation.rs` holds the walks. It uses nothing from `chance_regions`.

Regions that reach a high score are rare, so matches are made more likely until the score is
reached: 0.809 instead of 0.5 at u = 0.5. After that the true `u` applies. Walks that end
before the score are thrown away. This leaves the counted shares as they are: a path is drawn
too often by a factor that depends only on the score it has climbed to, and since the score
rises 1 point at a time, every path arrives at exactly the score asked for. So all kept paths
share one factor. The sides of panel c are drawn with the true `u` throughout.

The tests check that:

- the fast walk gives the same answer as a slow one, which writes all scores down first, on
  all 65,536 sequences of 16 matches and mismatches;
- making matches more likely does not change the shares, against 50,000 regions drawn
  without it, at score 6, which is reached often enough;
- a seed completed late counts only if the score is at S then or later, on sequences of up to
  26 positions (two of them are drawn below);
- the share of walks that are kept is what the formulas say it should be;
- the predicted columns of the tables are what the formulas give now, and the other columns
  fit together: the shares follow from the counts, and λ and its standard error from the
  number of sides and `mean_gain`;
- the tables hold the cases and counts named on this page, and the numbers in the table under
  Result and in its first point are those of the tables.

![Two walks of the score with the same first 22 positions, k = 5 and S = 8. Both reach 8 at position 14, then drop to 2 and complete five matches in a row at 7. On the left the region ends and no seed is counted. On the right the score is back at 8 and the seed is counted](run_completed_below_the_score.png)

## Redraw

A small run of all cases, which prints its tables and takes under a second:

```bash
cargo run --release --no-default-features --example chance_region_simulation -- pilot
```

The run on this page. It writes `simulated_seed_probability.tsv` and
`simulated_lambda_with_drop.tsv`, and gives the same numbers every time. It ends with an error
if a comparison does not come out as it does here:

```bash
cargo run --release --no-default-features --example chance_region_simulation -- final docs/chance_regions
```

The figures, from these and the other tables in the folder:

```bash
cargo run --release --example chance-region-figure --manifest-path docs/chance_regions/figure/Cargo.toml -- docs/chance_regions
```

`reached` is the number of regions that reached the score, out of `drawn` walks. The walks are
drawn with matches made more likely, so `reached` / `drawn` is not the chance of reaching the
score: at u = 0.5 and score 30 that is 2.3 in 10 million. `seeded` is the number of those
regions that hold a seed. `seeded_on_arrival` is the wrong count described under Result.
`standard_error` comes from the counts. For the seed cases, `difference_in_standard_errors`
uses the error expected if the prediction is right, which is slightly different.

In `simulated_lambda_with_drop.tsv`, `mean_gain` is the mean number of points gained per side,
and `new_best_chance` is the chance of gaining one more point, `mean_gain` / (1 + `mean_gain`).
`lambda_with_drop` is −ln(`new_best_chance`), as defined in the [README](README.md#the-model),
and the column of the same name in `lambda_with_drop.tsv` is its prediction.
