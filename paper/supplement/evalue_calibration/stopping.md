# How often does calibration stop too early?

![Early stops by alphabet](figures/stopping.svg)

The current rule stopped early in **30 of 480 testable random fits (6.25%)**. It happened for 11 of the 16 alphabets that could test a stop. gbmr7 accounted for 8 of the 30 false alarms. Thirteen stops removed at least eight usable bins, enough to replace the entire fitted interval.

**I recommend testing an eight-bin safeguard on known protein families before changing the default.** Leave the current decision alone unless it would discard a full window of eight or more usable score bins. In that case, also look for two adjacent bins where the database counts each exceed their shuffled counts and the combined excess passes the threshold below. Use the later stop. If there is no such pair, keep the full range available for fitting. The final regression still uses at most eight bins.

That change reduced false stops from 30 to 17, including a drop from 13 to zero for stops that cut a full window. Simply requiring two separate significant bins avoided all false stops but missed 242 of 456 simulated 50% increases, compared with 43 for the current rule and 45 for the safeguard.

Those simulated increases cover only the last three usable bins. A correct stop there drops three bins, so the safeguard can only change stops that come too early. When I raised the last eight bins by 10%, the current rule kept every raised bin in 203 of 390 fits and the safeguard in 243. With ten raised bins the counts were 105 and 167 of 330. For rises of 20% or more, the number of fits that kept every raised bin differed by at most two between the rules. The safeguard therefore misses more small, wide increases. [All rises tested](tables/stopping.md#rises-that-cover-eight-or-ten-bins).

## What changed in searches?

The search counts each query and target once. The ratio is pairs found divided by the cutoff times the number of queries. A ratio of 1 means the expected number of chance pairs appeared. At E ≤ 10, 551 random queries give 5,510 expected pairs.

| Random searches affected by the safeguard | Closer to 1 at E ≤ 10 | Within 0.8–1.25 before | Within 0.8–1.25 after |
|---|---:|---:|---:|
| First 20 databases, used to choose the safeguard | 9/10 | 2/10 | 9/10 |
| Fresh databases 21–30 | 3/3 | 1/3 | 3/3 |
| Combined | 12/13 | 3/13 | 12/13 |

On the three fresh cases the pair counts went from 5,048 to 5,343 for gbmr4, and from 0 to 4,763 and 1,255 to 4,944 for gbmr7. At each of the other three cutoffs, two of the three improved. Only two alphabets triggered this change on fresh data. The 13 affected comparisons are a selected subset. They cannot estimate how close all searches are to 1.

For shuffled yeast queries against real E. coli, only gbmr7 and polarity4 changed among 17 fitted alphabets. At E ≤ 10 both had returned zero. They now returned 5,428 and 4,172 pairs against 7,590 expected, still conservative. Pooling alone reduced gbmr4 from 5,196 to 467 pairs. The safeguard kept its original fit.

[All rules, simulated increases and cutoffs](tables/stopping.md) · [Every fit](tables/stop_results.csv) · [Measured pair counts](tables/stop_pairs.csv)

## Which alphabets could test a stop?

I attempted 691 random calibrations. Of 510 successful fits, 480 had enough usable score bins to reach the stopping test. The 30 protein20 fits used fewer than nine usable bins each. That leaves the stopping rule untested on protein20. This experiment uses the default fitted model, separate from the automatic closed form.

At k = 10, sdm12, mmseqs12, wass14, hsdm17, uniprot18 and massspec18 gave no fit on any of the 30 draws. At k = 15, cys2 had only one random trial because of its cost. It produced 472,080,978 regions and 472,090,934 shuffled regions but fewer than four usable score bins above the peak. Changing the stopping rule cannot fix a lack of usable bins.

## What counts as stopping early?

Independently drawn residues have no family relationships. After excluding self matches, any decision to cut off a usable score range because relatives might be present is a false alarm. That does not mean every such decision materially changes an E-value. The analysis reports how many usable score bins each rule discards.

The [current code](https://github.com/seanome/kmerseek/blob/84cda781b2d3db4ad26f0b317b39bc07ed7b461f/src/rust/evalue.rs#L466-L512) counts regions in half-unit intervals of the scaled score λS. It starts after the most populated nonzero score bin. Each usable bin has at least 30 regions from the database queries and 30 from the same queries shuffled to preserve adjacent amino acid pairs. The first eight usable bins establish a trend. With four to eight bins a fit is possible but the stopping rule never gets to test another bin.

For counts C and R, the program compares ln(C/R) to the trend extrapolated from those first eight bins. It stops if the difference exceeds 0.05 + 2√(1/C + 1/R). A falling trend can make ordinary counts look excessive. A rising trend can hide a real excess. The code fits the last eight accepted bins, or all accepted bins if fewer than eight remain.

Of the 30 premature stops, 25 followed a downward trend in the first eight bins. All 13 stops that discarded a full window followed a downward trend. In 12 of those 13, the triggering bin would have passed the same noise check against a ratio of 1. The [decision table](tables/stop_results.csv) gives the slope per bin, extrapolated ratio, observed ratio and direct upper limit for each stop.

I tested two changes on the same score counts. Both keep the first eight bins, the noise allowance and the final fit unchanged.

* **Direct comparison** tests ln(C/R) against zero plus the allowance. Each query has exactly one shuffled counterpart here.
* **Two consecutive bins** requires that direct test to pass twice at adjacent scores. It excludes both bins from the fit, starting with the first. A gap or a lone excess at the end cannot trigger it.

The positive control raises counts in the last three usable bins by 50% or 100%, rounding to whole counts. It requires at least eleven usable bins and three adjacent final bins. The test isolates the stopping decision by holding the eligible bins fixed. It does not simulate a family of related proteins. A stop before the added signal is a false alarm. A stop at the first affected bin identifies the onset exactly. A second control raises the last eight or ten bins by 10%, 20%, 50% or 100%, with at least eight usable bins before the rise. I added it after choosing the safeguard.

After examining draws 2 through 9, I added a third option. Requiring two separate tests to pass missed small increases. **Pooling** requires both adjacent bins to exceed their own shuffled counts, then tests the combined counts with the same formula but 2.5 instead of 2. The larger multiplier is a precaution against repeated tests. This is a candidate, not a fitted optimum. The first bins of the added signal can raise a two-bin sum even when only the second bin is affected. I report how often a rule cuts one clean bin as well as how often it finds the exact onset. Draws 11–20 were set aside to check this choice.

A narrower option uses the **later** of the current and pooled stopping points. If either method reaches the end, keep all usable bins. This requires evidence from both tests before truncating. It can miss a real signal if the original trend rises too fast. I added this option after seeing which ranges changed for real E. coli, before evaluating the searches or draws 11–20.

The **eight-bin safeguard** (targeted) leaves the current decision alone if it drops fewer than eight usable bins. Otherwise it takes the later of the current and pooled stops. Eight is the size of the full fit window in the code. I chose this restriction after examining the first 20 databases. I fixed it before running databases 21 to 30.

This choice separates a false alarm from its effect on a search. At E ≤ 10 on the first 20 databases, moving to the later stop improved 9 of the 10 searches that lost a full window. The share within 0.8–1.25 went from 2/10 to 9/10. Among the other 10 early stops only 3 improved, and all 10 were already within that range. At E ≤ 1 the later stop moved 9 of those 10 smaller losses farther from 1. This is why the targeted rule tolerates some false alarms.

## Reproduction

The analysis uses the default fit in [kmerseek 84cda781](https://github.com/seanome/kmerseek/tree/84cda781), with 200 database queries, calibration seed 1, one shuffled copy per query, and the k-mer sizes in [alphabets.csv](tables/alphabets.csv). The same E. coli lengths and residue frequencies are used throughout. Results describe this composition, these lengths and these settings. The alphabets share their inputs, so counting 480 tests does not imply 480 independent samples.

* Draw 0 is real E. coli. Draw 1 uses residue order of first appearance with seed 2. Draw 2 uses alphabetical order with seed 2. These repeat the [two gbmr7 controls](gbmr7.md). Draws 3 to 20 use first appearance and the draw number as the seed. Each draw has 4,403 proteins. The database hashes identify the inputs. The 551 random queries use a separate seed of 1. The 759 shuffled yeast queries preserve adjacent residue counts.
* From the supplement directory, `make stopping` uses the committed [score counts](tables/stop_counts.csv) and [search counts](tables/stop_pairs.csv) to regenerate the [decisions](tables/stop_results.csv), figure, tables of constants and [summary](tables/stopping.md). It requires Python 3.10 or later and its standard library. The counts and reference columns store alternating bin indices and cumulative counts as `index:count`. Multiply an index by 0.5 to get the score. The selected column includes the full interval marked by the program, including gaps. Only bins that meet both count thresholds enter the regression.
* On Sherlock, the [index job](scripts/part_b/stops.sbatch) ran as array 57132014 for the 23 common settings and 57131996 for cys2 alone with task 1, argument `cys2` and 90 minutes. Use a submission folder with ecoli.fasta, alphabets.csv and [draw.py](scripts/stopping/draw.py). Run [collect.py](scripts/stopping/collect.py) from the supplement directory with the completed output folders as arguments. [evaluate.py](scripts/stopping/evaluate.py) replays the Rust fit on every histogram and checks the stopping point, selected interval, K and r. It writes both lists of searches.
* The [validation job](scripts/part_b/stop-search.sbatch) needs the original query files, draw.py, make_queries.py and found_over_expected.py in the submission directory. For this batch job both original random databases can also be regenerated with draw.py in compare-gbmr7/194 and compare-gbmr7/195. The search list uses only draw 1 of these two because draw 2 had no change. [Job 57132369 inputs](tables/stop-search.tsv) cover draws 0 to 2. [Array 57132450 inputs](tables/repeat-search.tsv) cover later draws, with tasks 1 and 2 and argument `repeat-search.tsv`. Each tab-separated line gives draw, alphabet, k, method, K and r. The jobs supply the constants to the same binary, with two shared k-mers required. Pass the three completed job folders to [search_results.py](scripts/stopping/search_results.py) to rebuild the pair counts. The later rule selects one of the two measured fits. There is no third search.
* For fresh validation, array 57133307 ran the same index job with tasks 1 to 5 and the `fresh` argument. It generated draws 21–30 using the draw number as seed. It used [fresh.py](scripts/stopping/fresh.py), collect.py and evaluate.py in the submission directory to select only the fits affected by the eight-bin safeguard. Supply the new index output directories alongside the original ones to collect.py and their search subdirectories alongside the first three search folders to search_results.py. [The selected constants](tables/fresh-search.tsv) use the same six columns. The entire fit comparison uses the existing binary. No change to the search program is needed to reproduce the experiment.
