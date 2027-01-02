# Why did the gbmr7 controls disagree?

The fit explains most of the difference. I kept the search code and sequences fixed within each row and changed only the two constants K and r. Using the early fit from PR 194 suppressed nearly all matches in every case.

| Query source | Database source | Pairs with PR 194 fit | Pairs with PR 195 fit |
|---|---|---:|---:|
| PR 194 | PR 194 | 1 | 5,153 |
| PR 194 | PR 195 | 1 | 5,109 |
| PR 195 | PR 194 | 4 | 5,253 |
| PR 195 | PR 195 | 2 | 5,336 |

Each search expected 5,510 pairs at E ≤ 10 across 551 queries. [All four cutoffs](tables/gbmr7_swap.csv) reproduce the original counts when query, database and fit come from the same PR. These eight diagnostic searches are separate from the 48 Part B searches.

## How often two residues match

Fig. 1 groups AEFIKLMQRVWY together. That one class covers about 63% of Swiss-Prot residues. The other six classes are DN, CH, T, S, G and P.
If two residues are drawn independently, the probability that they belong to the same class is the sum of the squared class shares. The large class alone contributes 0.629², or about 94% of the total probability of 0.421.

The two random E. coli databases give almost the same answer. Among residues in those seven classes, AEFIKLMQRVWY accounts for 64.51% and 64.44%. It contributes about 95% of chance matches at a single position in each database.
For two independent strings of ten such residues, the probabilities of an exact class match are 0.000267 and 0.000262. These describe random starting positions. The search also requires two shared k-mers and scores the extended match.

## Where the fits separated

The [stopping rule](https://github.com/seanome/kmerseek/blob/84cda781b2d3db4ad26f0b317b39bc07ed7b461f/src/rust/evalue.rs#L466-L508) looks for an excess of high scores that might indicate relatives. Here both databases contain independently drawn residues. The program compares each score bin with a shuffled version of the same proteins. It fits a trend through the first eight usable log ratios and stops if a later ratio rises too far above that trend.

For PR 194 the trend fell. At x = 9.5, where x is the raw score times the pair’s scale factor λ, it predicted a ratio of 0.9450. The upper limit was 1.00049. The observed ratio of 162,393 to 162,060 was 1.00205. That small excess stopped the fit. For PR 195 the trend rose and the test never stopped the fit early.

| Random database | Fitted x range | Fitted slope magnitude | Slope magnitude over 18.5 to 22.5 | Regions at x ≥ 20 | Fit predicts |
|---|---:|---:|---:|---:|---:|
| [PR 194](tables/gbmr7_194.csv) | 5.5 to 9.5 | 0.340 | 0.655 | 340 | 42,834 |
| [PR 195](tables/gbmr7_195.csv) | 18.5 to 22.5 | 0.665 | 0.665 | 419 | 423 |

The early fit makes chance matches look much more frequent than they are at high scores. That inflates E-values and removes pairs at the reporting cutoff. The common interval is a diagnostic chosen after seeing the data. It still needs an independent test before use as a default. Region counts here come from 200 calibration queries. The search results count distinct query and target pairs across 551 queries.

Both original searches of real E. coli with shuffled yeast found zero pairs at E ≤ 10. They used the same slope of 0.147. The random control alone cannot tell us where genuine relatives begin in a real proteome.

## How to repeat the comparison

The first attempt (57131129) stopped before indexing because the GCC 12 runtime lacked CXXABI_1.3.15. Sherlock job 57131388 loaded GCC 14 and used kmerseek at `84cda781` throughout. It used the random E. coli sequences from PR 194 and regenerated the other set with the [PR 195 input script](https://github.com/seanome/kmerseek/blob/acc7a7e09148fcb11ed9c98871aef875a5dddf5f/paper/supplement/evalue_calibration/scripts/part_b/make_queries.py) on the same original proteomes. Both scripts sample amino acids according to their frequencies, with seed 1 for queries and 2 for the database. PR 194 lists the amino acids in order of first appearance. PR 195 sorts them alphabetically. The same random numbers therefore select different amino acids.

Put each pair of random FASTA files under its PR number in the submission directory, alongside the scripts from `scripts/part_b`. The [batch script](scripts/part_b/gbmr7.sbatch) saves the full precision constants from each index and supplies them to the same search program. To check the two fitted slopes offline, run `python scripts/part_b/gbmr7.py` from the supplement directory. To rebuild the search table, the [analysis script](scripts/part_b/gbmr7.py) takes the job output directory as its argument. Run it from the supplement directory with the two input folders beside the job output. It checks the input hashes, the fitted slopes, the selected score ranges and the counts by length.

Input SHA-256 checksums

```
62c5f857d53328b233366d835ce6adb2243c81f053b4386962aa5085bac760db  194/ecoli_random.fasta
fc7d7a7f00a4085fa8a9adcfb6e8204262be92f8f2355e3702dd23a3259d6e6c  194/ecoli_random.sub8.fasta
2c38b3b66b449a623abd712b9beef4e8f90fe00bb70224a4b2f4a5470f186771  195/ecoli_random.fasta
4657c3c543f9256bd4180a173d7244c5518c7d48d06083d754d3e9b45086fd7a  195/ecoli_random.sub8.fasta
```
