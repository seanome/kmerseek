# Does fitting on 1,000 proteins instead of 200 give better E-values?

kmerseek turns a match score into an E-value with two numbers, K and r_database. `kmerseek index`
measures them by searching some of the database's own proteins against it (`--ka-queries`, 200 by
default) and fitting a line to the scores: [how the fit works](../../evalue.md#r_database-and-k-two-numbers-per-index-measured-when-it-is-built).
r_database says how fast the counts fall as the score rises: it is minus the slope of that line, and 1
is what independent positions would give. K comes from the line's height.
Which 200 are drawn changes the E-values. This test fits on 200 and on 1,000 and compares.

**The default stays at 200.** On E. coli, three draws of 1,000 agreed better than three draws of 200,
clearly for `funcgroups8`, less clearly for `gbmr4`, and by an amount that can be luck for
`hp_lehninger2`. For `funcgroups8` and `hp_lehninger2` the E-values were further from right on
average, for `hp_lehninger2` only at E ≤ 1 and E ≤ 0.1. `gbmr4` passed all three checks on E. coli,
but on yeast it got no closer to right. On yeast the average changed by 0.013 or less for every
alphabet.

![Chance pairs found over promised for three draws of 200 and of 1,000 fitted proteins on E. coli and yeast, and against the lowest score fitted](../../images/ka_queries_200_vs_1000_ecoli_yeast.png)

**a, b**: each mark is one draw of fitted proteins, draws 1, 2 and 3 from top to bottom in a row.
1 is right; below 1 the E-values are too high. **c to e**: the same draws against the lowest score
their line was fitted to. Marks that would hide each other are moved apart sideways; the scores are
in steps of 0.5.

## Plan, written before the 1,000-protein runs

- Alphabets, each at the k from which UniRef50 no longer holds every possible k-mer, or for
  `hp_lehninger2` the human proteome: `funcgroups8` k = 8, `hp_lehninger2` k = 19, `gbmr4` k = 10.
- Three draws each (`--ka-seed` 1, 2, 3), everything else at the defaults of PR 193
  (commit 4035268). All 18 runs use that one binary. So `funcgroups8` is fitted on pairs that share
  at least 1 k-mer, the other two on pairs that share at least 2, and every search needs 2.
- Choose on E. coli and random E. coli. Run yeast once, afterwards.
- A reading is chance pairs found divided by pairs promised, for all query lengths together,
  per search and per E-value cutoff (10, 1, 0.1). 1 is right.

Raise the default only if all three hold on E. coli and random E. coli:

1. The draws move closer together: for each alphabet, the median over its readings of
   (highest draw minus lowest draw) is smaller with 1,000.
2. The readings do not move away from 1: for each alphabet, the mean distance from 1 grows by
   no more than 0.05.
3. No average of three draws goes from 1.25 or below to above 1.25.

If they hold for some alphabets only, the default stays and those alphabets are reported.
Three draws give a rough spread, so a small difference in spread is not evidence.

Not all of this was unknown when the plan was written. At 200 proteins there are 81 readings of
three draws, so 243 ratios. 141 of them were already in [the test of shared
k-mers](../ka_min_shared_kmers/README.md): on E. coli every draw of `funcgroups8` and
`hp_lehninger2` and the first of `gbmr4`, on yeast the first draw of each. No fit on 1,000 had been
run.

The plan did not say how to treat real proteins of the other species. Some of their matches are
relatives, not chance, so pairs annotated alike are left out, as in the older test. This decides check
3 for `gbmr4`: with those pairs counted, real yeast proteins on E. coli go from 1.06 to 1.25 at
E ≤ 1 (1.254, just above the limit), and `gbmr4` fails it. The default stays at 200 either way.

## Results

A search promises E chance pairs per query at E-value E. A median spread near 0 means the draws
agree. A mean distance from 1 of 0 would be right. "With random" adds the searches of a random
database with the same amino acids, as the plan asks. Only the first three rows decide. Check 1 is
that the spread got smaller, check 2 that the distance grew by no more than 0.05, check 3 that
nothing went newly above 1.25.

| alphabet, k | database | readings | median spread, 200 proteins | median spread, 1,000 proteins | mean distance from 1, 200 proteins | mean distance from 1, 1,000 proteins | checks 1, 2, 3 |
|---|---|---|---|---|---|---|---|
| `funcgroups8`, 8 | E. coli with random | 15 | 0.601 | 0.066 | 0.556 | 0.783 | yes, **no**, yes |
| `gbmr4`, 10 | E. coli with random | 15 | 0.360 | 0.119 | 0.334 | 0.203 | yes, yes, yes |
| `hp_lehninger2`, 19 | E. coli with random | 15 | 0.159 | 0.080 | 0.248 | 0.326 | yes, **no**, yes |
| `funcgroups8`, 8 | yeast with random | 12 | 0.115 | 0.124 | 0.378 | 0.375 | **no**, yes, yes |
| `gbmr4`, 10 | yeast with random | 12 | 0.047 | 0.036 | 0.316 | 0.329 | yes, yes, yes |
| `hp_lehninger2`, 19 | yeast with random | 12 | 0.089 | 0.066 | 0.409 | 0.396 | yes, yes, yes |

The readings are of shuffled, reversed and real proteins of the other species, shuffled E. coli
proteins, and random proteins on the random database. Reversed and real proteins can match relatives
in the database that are not annotated alike (6 of the 15 readings on E. coli, 6 of the 12 on
yeast), so 1 is not surely right for them. Mean distance from 1 on E. coli, 200 → 1,000, for parts
of the readings:

| alphabet, k | E. coli alone | random alone | shuffled and random queries | E ≤ 10 | E ≤ 1 | E ≤ 0.1 |
|---|---|---|---|---|---|---|
| `funcgroups8`, 8 | 0.676 → 0.958 | 0.076 → 0.081 | 0.540 → 0.676 | 0.515 → 0.749 | 0.561 → 0.801 | 0.591 → 0.798 |
| `gbmr4`, 10 | 0.376 → 0.231 | 0.166 → 0.088 | 0.351 → 0.232 | 0.237 → 0.197 | 0.365 → 0.226 | 0.399 → 0.184 |
| `hp_lehninger2`, 19 | 0.284 → 0.382 | 0.104 → 0.099 | 0.220 → 0.283 | 0.182 → 0.143 | 0.214 → 0.316 | 0.349 → 0.518 |

- `hp_lehninger2` got closer to right at E ≤ 10, the default `--max-evalue`, and further from it at
  E ≤ 1 and E ≤ 0.1.
- kmerseek warned about one fit: `funcgroups8` on E. coli, 200 proteins, draw 3, r_database 0.438. It
  warns below 0.5. The three fits on 1,000 have 0.574, 0.689 and 0.569, so they give no warning, yet
  find only 0.002, 0.058 and 0.002 of the promise at E ≤ 1 with shuffled E. coli proteins.
- By query length, one average goes newly above 1.25: `gbmr4`, real yeast proteins of 500 residues
  or more on E. coli, E ≤ 0.1, from 1.03 to 1.35.
- Real yeast proteins found fewer E. coli proteins annotated like them with `funcgroups8`: 426
  pairs instead of 573 at E ≤ 10, over three draws. `gbmr4` found 1,474 instead of 1,428, and
  `hp_lehninger2` 531 instead of 528.

## Which scores the line was fitted to

The line is fitted to 4 nats of scores (a nat is a factor of e, 2.7, in how rare a score is). kmerseek
compares the counts of the real proteins with those of their shuffled copies, and draws a line
through the ratio in the 8 lowest bins it can use. The fitted scores end where the ratio climbs
clearly above that line, which kmerseek takes as the start of relatives. When it never does, they are
the highest scores with at least 30 matches from the real proteins and 30 from the shuffled copies.
Where they start changed from draw to draw:

- `funcgroups8` on E. coli: the higher the start, the closer to 1, with 200 or 1,000 proteins (panel
  c). All six fits ended at such a climb. Yeast does not show this: the one fit that starts at 17.0 is
  further from 1 than four of the five that start at 13.5.
- `gbmr4` on E. coli: kmerseek saw no climb in two of the 200-protein fits. They start at 16.5, and at
  E ≤ 1 and E ≤ 0.1 they are the furthest from 1. The other four fits start at 9.5 to 12.
- `hp_lehninger2` on E. coli: the fits on 1,000 start at 13 to 14.5, those on 200 at 12 or 12.5.
  On average the fits on 1,000 are further from 1 at E ≤ 1 and E ≤ 0.1, and closer at E ≤ 10. These
  runs do not show why.

No run changed only these scores, so this does not show that they are the cause.

## Limits

- Three alphabets, three draws, two small proteomes, `--scaled 1`. "Further from right" is what the
  plan's rule measured, not proof that 1,000 is worse. For every alphabet the draws of 200 and of
  1,000 overlap. Mean distance from 1 of each draw, on E. coli with random:

  | alphabet, k | 200 proteins, draws 1, 2, 3 | 1,000 proteins, draws 1, 2, 3 |
  |---|---|---|
  | `funcgroups8`, 8 | 0.249, 0.610, 0.809 | 0.804, 0.741, 0.802 |
  | `gbmr4`, 10 | 0.352, 0.448, 0.201 | 0.162, 0.180, 0.266 |
  | `hp_lehninger2`, 19 | 0.173, 0.270, 0.302 | 0.296, 0.321, 0.359 |

- If the six draws of an alphabet are split into three and three in all 20 ways, a drop in median
  spread as large as the one found comes up in 1 of them for `funcgroups8`, 3 for `gbmr4` and 8 for
  `hp_lehninger2`.
- The draws were compared at E ≤ 10, 1 and 0.1 only. For much smaller E-values on E. coli the
  `hp_lehninger2` draws do not agree better: r_database ranges over 0.060 with 200 proteins and 0.072
  with 1,000.
- 1,000 is almost a quarter of E. coli's 4,403 proteins, so its draws share proteins. Part of the
  smaller spread comes from that. Each draw of 1,000 also holds the 200 of the same `--ka-seed`.
- By Slurm's clock, whole jobs with their searches took 1.2 to 2.9 times as long with 1,000. The job
  times are not in this folder. Making one index, which includes the fit, took 2.6 to 6.8 times as
  long, by the times of the files in the archive.

## Files

- `ecoli/`, `yeast/`: `readings.tsv` has every reading with its three draws and the pairs found and
  promised. `fits.tsv` has every fit, the scores it used, how many k-mers a counted pair shares, and
  the score where kmerseek saw the climb it takes as the start of relatives. Four fits on random
  databases have one too, by chance.
- `results.tar.xz`: what `scripts/evalue_check/run_checks.sbatch` wrote, without the hit lists. Each
  run had `INDEX_ARGS="--ka-queries N --ka-seed D"`. For real proteins the readings are class
  `unannotated` of the `.classes.tsv` files, and the numbers by query length are its rows with a
  `group` other than `pooled`. The pairs annotated alike are class `annotated`. Class `all` of
  `yeast.sub8.on.ecoli.tsv` has the 1.06 and 1.25 with those pairs counted.
- The binary's checksum in each `settings.txt`, 6fdda392…, is that of the build of commit 4035268.

```bash
mkdir -p ka_queries_results && tar xJf docs/validation/ka_queries/results.tar.xz -C ka_queries_results
python scripts/evalue_check/ka_queries_tables.py ka_queries_results \
    --out docs/validation/ka_queries/ecoli
python scripts/evalue_check/ka_queries_tables.py ka_queries_results \
    --out docs/validation/ka_queries/yeast --databases yeast yeast.random_db
python scripts/evalue_check/plot_ka_queries.py docs/validation/ka_queries \
    --out docs/images/ka_queries_200_vs_1000_ecoli_yeast
```
