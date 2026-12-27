# Does masking low-complexity segments let `region-scaled` pass?

No. Under HP, two membrane proteins with no shared annotation still get E-values that are too low. No default
changes. The readings are for `main` at 84cda78 (kmerseek 0.6.1), 26 December 2026, and must be
measured again after the pull requests on the closed-form K, the search area and the shared k-mer
filter merge.

**K-mer sizes.** gbmr4 was measured at k = 10 and HP (hp_lehninger2) at k = 15. E-value tests now use, for each
alphabet, the smallest k at which at least one possible k-mer is absent from UniRef50: 10 for
gbmr4, the size used here, and 29 for hp_lehninger2. So the HP result here is for the old size and
says nothing about k = 29. A later comparison of the two rules, with and without the
mask, will cover the new sizes.

![Pairs found over pairs expected at E ≤ 10](../images/mask_before_rule_ecoli_yeast.png)

The figure shows E ≤ 10 only. The rows where gbmr4 fails under C are all at E ≤ 0.1.

A search with E-values that are right finds as many chance pairs as they promise, and reads 1
("found over expected"). Above 1 the E-values are too low. An option passes when no group reads
above 1.25.

| Option | Rule (`--pr-same-from`) | `--seg-mask` |
|---|---|---|
| A, the default | `region-length-scaled` | off |
| B | `region-scaled` | off |
| C | `region-scaled` | on |
| D | `region-length-scaled` | on |

Membrane pairs: both proteins have a transmembrane feature in UniProt, and they share no Pfam,
InterPro, PANTHER, eggNOG or OrthoDB identifier. Other pairs: they share none either, and at least
one has no transmembrane feature.

## Verdict

The choice was made on E. coli and committed (0038b41) before B, C and D were searched on yeast.
The shared default run had already searched yeast with A.

**gbmr4 (k = 10): C fails the rule as written, A stays.** gbmr4 shows no membrane excess
to repair at E ≤ 10 (B reads 0.86 on E. coli and 0.66 on yeast) or at E ≤ 1 (0.73 and 0.82). At
E ≤ 0.1 there are too few pairs to say (6 and 5). Every row of C above 1.25 is at E ≤ 0.1. The
clearest of them has 13 pairs where 6.5 are expected.

**HP (hp_lehninger2, k = 15): C fails, A stays.** Membrane pairs, all queries together:

| Database | E ≤ | A | B | C | D |
|---|---|---|---|---|---|
| E. coli | 10 | 1.10 | 2.10 | 1.49 | 0.88 |
| E. coli | 1 | 1.27 | 2.87 | 1.62 | 1.02 |
| yeast | 10 | 0.85 | 1.99 | 1.54 | 0.73 |
| yeast | 1 | 0.67 | 1.68 | 1.41 | 0.63 |

The mask removes about half of the excess under `region-scaled`, not all of it. C also reads 1.32 on
reversed E. coli proteins of 500 and more residues searched against yeast (855 pairs, 650
expected), where B reads 1.10. D lowers the membrane pairs below A, and still has rows above 1.25.

*Length changes these numbers, not the verdict.* The table counts each target protein once. A long
protein collects more chance pairs, and E. coli membrane proteins are longer than its other
proteins: 21.9% of the proteins, 25.0% of the residues. In the random database, where a protein
keeps its length but has no membrane, their stand-ins take 26.2% (gbmr4) and 25.9% (HP) of the
pairs. In yeast they are 20.3% of the proteins and 19.0% of the residues, and take 20.3% (gbmr4) and
18.3% (HP). With targets counted by their residues, HP reads:

| Database | E ≤ | A | B | C | D |
|---|---|---|---|---|---|
| E. coli | 10 | 0.97 | 1.84 | 1.30 | 0.77 |
| E. coli | 1 | 1.12 | 2.51 | 1.42 | 0.89 |
| yeast | 10 | 0.91 | 2.12 | 1.64 | 0.78 |
| yeast | 1 | 0.71 | 1.80 | 1.50 | 0.67 |

B and C still fail. A's two readings above 1.25 at E ≤ 10 (1.28 and 1.31, E. coli) become 1.12 and
1.15.

| alphabet | option | rows | above 1.25 | above 1.25 by luck if all E-values were right | of those, chance < 0.01 | highest | mean distance from 1, pooled rows | passes |
|---|---|---|---|---|---|---|---|---|
| gbmr4 | A | 165 | 11 | 12.9 | 3 | 3.35 | 0.322 | no |
| gbmr4 | B | 165 | 13 | 12.9 | 4 | 5.58 | 0.307 | no |
| gbmr4 | C | 165 | 10 | 12.9 | 0 | 3.95 | 0.270 | no |
| gbmr4 | D | 165 | 9 | 12.9 | 0 | 2.63 | 0.336 | no |
| hp | A | 165 | 11 | 12.9 | 2 | 2.63 | 0.339 | no |
| hp | B | 165 | 26 | 12.9 | 17 | 6.28 | 0.355 | no |
| hp | C | 165 | 22 | 12.9 | 12 | 3.95 | 0.275 | no |
| hp | D | 165 | 8 | 12.9 | 1 | 2.63 | 0.335 | no |

**No option could be expected to pass this rule.** Many rows expect fewer than 10 pairs, where 1.25
is within ordinary luck. If all E-values were right, about 13 of the 165 rows would still read
above 1.25 (Poisson counts, pairs taken as independent; pairs from one query are not, so the
chances in the tables are too small). For gbmr4, C and D have no row with less than a 1 in 100 chance. For HP,
luck does not explain B and C: 17 and 12 of their rows have less than that. A has some for both
alphabets: 43 pairs against 16.8 (gbmr4, reversed proteins on yeast, E ≤ 0.1, 300 to 499 residues)
and 19 against 7.6 (HP membrane pairs on E. coli, E ≤ 1, 300 to 499), so today's default is not
clean either. In the first group C finds 22. Searching every protein, not every 8th, would show
whether C is right for gbmr4.

## What SEG hides

| Proteome | Transmembrane residues | Hidden by SEG | Share | Share of all other residues |
|---|---|---|---|---|
| E. coli | 122,366 | 21,970 | 0.18 | 0.04 |
| yeast | 120,993 | 15,060 | 0.12 | 0.09 |

SEG leaves 82% (E. coli) and 88% (yeast) of transmembrane residues in view. Hiding those is what a
membrane mask would add. SEG looks for few kinds of amino acid. A transmembrane helix mixes L, I, V, F, A and G,
which SEG sees as varied and HP writes as one letter.

## Related pairs found

Real yeast queries on E. coli, E ≤ 10. KEGG Orthology is gone from UniProt 2026_04, and no yeast
protein shares an eggNOG or OrthoDB identifier with an E. coli protein: UniProt lists eukaryotic
groups for one and bacterial groups for the other. PANTHER families and subfamilies stand in, so
the totals differ from the earlier 51 of 170.

| Setting | Related by | Pairs | A | B | C | D |
|---|---|---|---|---|---|---|
| gbmr4 | PANTHER family | 201 | 110 | 110 | 109 | 108 |
| gbmr4 | PANTHER subfamily | 73 | 49 | 49 | 49 | 48 |
| HP | PANTHER family | 201 | 72 | 73 | 70 | 72 |
| HP | PANTHER subfamily | 73 | 27 | 27 | 26 | 27 |

## Checks

- **Known-answer control: failed in some rows.** On random proteins C should agree with B, and D
  with A, within 5% in every row. Of 60 rows, 13 do not. All 13 are at E ≤ 1 or 0.1, most with few
  pairs. Where both
  searches found pairs, the largest gap is 0.29, 5 pairs against 7. One is a pooled row: 289 pairs under A and 308
  under D (HP, yeast, E ≤ 1). The table is below. SEG is not idle on random proteins: it hides 2.4% of the
  residues of the random E. coli database. The HP fits count 10% (E. coli) and 8% (yeast) fewer
  regions with the mask.
- **Reproduction: passed.** B on HP membrane pairs, yeast on E. coli, reads 2.10 (E ≤ 10) and 2.87
  (E ≤ 1), 11% and 21% above the earlier 1.90 and 2.38 and inside the 25% allowed.
- A, fitted during each search, gives the same 22 tables as the shared default run, fitted at
  indexing.
- The annotated, membrane and other shares of all pairs add up to 1.
- The Python SEG used for the residue counts agrees with `src/rust/seg.rs` on every residue of the
  10,470 proteins.

## How to repeat it

The jobs read the scripts from `$SHARED/scripts`. Copy them there before submitting `setup.sbatch`,
from the top of the repository:

```bash
export SHARED=<folder to give setup.sbatch>
mkdir -p $SHARED/scripts
cp scripts/evalue_check/*.py scripts/evalue_check/*.sbatch $SHARED/scripts/
```

The searches run on Sherlock, one array task per option, after `setup.sbatch`:

```bash
export SHARED=<the same folder> RUNS=<new folder>
export BIN=$SHARED/bin/kmerseek.before DATABASES="ecoli ecoli.random_db"
OUT=$RUNS/gbmr4 ALPHABET=gbmr4 KSIZE=10 sbatch scripts/evalue_check/mask_experiment.sh
OUT=$RUNS/hp ALPHABET=hp_lehninger2 KSIZE=15 sbatch scripts/evalue_check/mask_experiment.sh
# after the choice
export DATABASES="yeast yeast.random_db"
OUT=$RUNS/yeast/gbmr4 ALPHABET=gbmr4 KSIZE=10 sbatch --mem=8G --time=02:00:00 scripts/evalue_check/mask_experiment.sh
OUT=$RUNS/yeast/hp ALPHABET=hp_lehninger2 KSIZE=15 sbatch --mem=8G scripts/evalue_check/mask_experiment.sh
# when all have ended: one folder per alphabet and option for mask_tables.py
rsync -a --exclude settings.txt $RUNS/yeast/gbmr4 $RUNS/yeast/hp $RUNS/
```

An index built with `--ka-queries 0` stores no fit, and a search of it extends no region unless told
to. The script therefore gives `--extend-mismatch-penalty 2 --extend-xdrop 8`, the default values.

[mask_before_rule_readings.tsv](mask_before_rule_readings.tsv) holds every reading: alphabet,
option, database, query kind, cutoff and group, 1,320 rows. The tables here and the figure come
from it (`mask_tables.py`, `mask_figure.py`). `membrane_and_related.py` counts the hidden
residues, the related pairs, and the membrane pairs expected by length. One yeast protein, P32897,
has a transmembrane feature with an unknown end (`1..?`): it counts as a membrane protein, but its
residues count as other residues.

## Every row above 1.25

| alphabet | option | database | query kind | E ≤ | group | pairs | expected | found over expected | chance of this many or more |
|---|---|---|---|---|---|---|---|---|---|
| gbmr4 | A | ecoli | random | 1 | 500 and more | 82 | 65.0 | 1.26 | 0.023 |
| gbmr4 | A | ecoli | random | 0.1 | pooled | 73 | 55.1 | 1.32 | 0.012 |
| gbmr4 | A | ecoli | random | 0.1 | 150 to 299 | 25 | 19.9 | 1.26 | 0.15 |
| gbmr4 | A | ecoli | random | 0.1 | 300 to 499 | 26 | 16.8 | 1.55 | 0.022 |
| gbmr4 | A | ecoli | random | 0.1 | 500 and more | 14 | 6.5 | 2.15 | 0.0071 |
| gbmr4 | A | ecoli | real, membrane pairs | 0.1 | pooled | 4 | 3.1 | 1.27 | 0.38 |
| gbmr4 | A | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| gbmr4 | A | ecoli | real, membrane pairs | 0.1 | 500 and more | 2 | 1.1 | 1.80 | 0.31 |
| gbmr4 | A | yeast | reversed real | 0.1 | 300 to 499 | 43 | 16.8 | 2.56 | 6.6e-08 |
| gbmr4 | A | yeast | real, membrane pairs | 0.1 | 300 to 499 | 3 | 0.9 | 3.35 | 0.062 |
| gbmr4 | A | yeast | real, other pairs | 0.1 | 300 to 499 | 29 | 15.8 | 1.84 | 0.0018 |
| gbmr4 | B | ecoli | random | 0.1 | pooled | 73 | 55.1 | 1.32 | 0.012 |
| gbmr4 | B | ecoli | random | 0.1 | 150 to 299 | 25 | 19.9 | 1.26 | 0.15 |
| gbmr4 | B | ecoli | random | 0.1 | 300 to 499 | 26 | 16.8 | 1.55 | 0.022 |
| gbmr4 | B | ecoli | random | 0.1 | 500 and more | 14 | 6.5 | 2.15 | 0.0071 |
| gbmr4 | B | ecoli | real, membrane pairs | 1 | under 150 | 8 | 6.3 | 1.26 | 0.3 |
| gbmr4 | B | ecoli | real, membrane pairs | 0.1 | pooled | 6 | 3.1 | 1.91 | 0.099 |
| gbmr4 | B | ecoli | real, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| gbmr4 | B | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| gbmr4 | B | ecoli | real, membrane pairs | 0.1 | 500 and more | 3 | 1.1 | 2.69 | 0.1 |
| gbmr4 | B | yeast | reversed real | 0.1 | 300 to 499 | 41 | 16.8 | 2.44 | 4.3e-07 |
| gbmr4 | B | yeast | real, membrane pairs | 0.1 | pooled | 5 | 2.6 | 1.96 | 0.12 |
| gbmr4 | B | yeast | real, membrane pairs | 0.1 | 300 to 499 | 5 | 0.9 | 5.58 | 0.0023 |
| gbmr4 | B | yeast | real, other pairs | 0.1 | 300 to 499 | 29 | 15.8 | 1.84 | 0.0018 |
| gbmr4 | C | ecoli | random | 0.1 | pooled | 71 | 55.1 | 1.29 | 0.022 |
| gbmr4 | C | ecoli | random | 0.1 | 300 to 499 | 25 | 16.8 | 1.49 | 0.036 |
| gbmr4 | C | ecoli | random | 0.1 | 500 and more | 13 | 6.5 | 2.00 | 0.016 |
| gbmr4 | C | ecoli | shuffled | 0.1 | under 150 | 17 | 11.9 | 1.43 | 0.096 |
| gbmr4 | C | ecoli | real, membrane pairs | 0.1 | pooled | 7 | 3.1 | 2.23 | 0.041 |
| gbmr4 | C | ecoli | real, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| gbmr4 | C | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 3 | 0.8 | 3.95 | 0.042 |
| gbmr4 | C | ecoli | real, membrane pairs | 0.1 | 500 and more | 3 | 1.1 | 2.69 | 0.1 |
| gbmr4 | C | yeast | reversed real | 0.1 | 300 to 499 | 22 | 16.8 | 1.31 | 0.13 |
| gbmr4 | C | yeast | real, other pairs | 0.1 | 300 to 499 | 24 | 15.8 | 1.52 | 0.032 |
| gbmr4 | D | ecoli | random | 0.1 | pooled | 71 | 55.1 | 1.29 | 0.022 |
| gbmr4 | D | ecoli | random | 0.1 | 150 to 299 | 25 | 19.9 | 1.26 | 0.15 |
| gbmr4 | D | ecoli | random | 0.1 | 300 to 499 | 25 | 16.8 | 1.49 | 0.036 |
| gbmr4 | D | ecoli | random | 0.1 | 500 and more | 13 | 6.5 | 2.00 | 0.016 |
| gbmr4 | D | ecoli | real, membrane pairs | 0.1 | pooled | 4 | 3.1 | 1.27 | 0.38 |
| gbmr4 | D | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| gbmr4 | D | ecoli | real, membrane pairs | 0.1 | 500 and more | 2 | 1.1 | 1.80 | 0.31 |
| gbmr4 | D | yeast | reversed real | 0.1 | 300 to 499 | 23 | 16.8 | 1.37 | 0.087 |
| gbmr4 | D | yeast | real, other pairs | 0.1 | 300 to 499 | 24 | 15.8 | 1.52 | 0.032 |
| hp | A | ecoli | random | 0.1 | 300 to 499 | 24 | 16.8 | 1.43 | 0.057 |
| hp | A | ecoli | real, membrane pairs | 10 | 300 to 499 | 97 | 76.0 | 1.28 | 0.012 |
| hp | A | ecoli | real, membrane pairs | 10 | 500 and more | 146 | 111.4 | 1.31 | 0.00097 |
| hp | A | ecoli | real, membrane pairs | 1 | pooled | 40 | 31.4 | 1.27 | 0.078 |
| hp | A | ecoli | real, membrane pairs | 1 | 300 to 499 | 19 | 7.6 | 2.50 | 0.00036 |
| hp | A | ecoli | real, membrane pairs | 0.1 | pooled | 4 | 3.1 | 1.27 | 0.38 |
| hp | A | ecoli | real, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| hp | A | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| hp | A | yeast | shuffled | 0.1 | under 150 | 17 | 11.9 | 1.43 | 0.096 |
| hp | A | yeast | real, membrane pairs | 0.1 | 150 to 299 | 1 | 0.8 | 1.30 | 0.54 |
| hp | A | yeast | real, membrane pairs | 0.1 | 500 and more | 1 | 0.4 | 2.25 | 0.36 |
| hp | B | ecoli | random | 0.1 | 300 to 499 | 23 | 16.8 | 1.37 | 0.087 |
| hp | B | ecoli | shuffled, own species | 0.1 | 500 and more | 9 | 6.5 | 1.38 | 0.21 |
| hp | B | ecoli | real, membrane pairs | 10 | pooled | 660 | 313.9 | 2.10 | 6.1e-65 |
| hp | B | ecoli | real, membrane pairs | 10 | 150 to 299 | 130 | 63.1 | 2.06 | 1.2e-13 |
| hp | B | ecoli | real, membrane pairs | 10 | 300 to 499 | 147 | 76.0 | 1.93 | 3.6e-13 |
| hp | B | ecoli | real, membrane pairs | 10 | 500 and more | 327 | 111.4 | 2.94 | 1.7e-61 |
| hp | B | ecoli | real, membrane pairs | 1 | pooled | 90 | 31.4 | 2.87 | 1.2e-17 |
| hp | B | ecoli | real, membrane pairs | 1 | 150 to 299 | 10 | 6.3 | 1.58 | 0.11 |
| hp | B | ecoli | real, membrane pairs | 1 | 300 to 499 | 26 | 7.6 | 3.42 | 1.4e-07 |
| hp | B | ecoli | real, membrane pairs | 1 | 500 and more | 52 | 11.1 | 4.67 | 6.3e-19 |
| hp | B | ecoli | real, membrane pairs | 0.1 | pooled | 11 | 3.1 | 3.50 | 0.00043 |
| hp | B | ecoli | real, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| hp | B | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 3 | 0.8 | 3.95 | 0.042 |
| hp | B | ecoli | real, membrane pairs | 0.1 | 500 and more | 7 | 1.1 | 6.28 | 0.00016 |
| hp | B | yeast | shuffled | 0.1 | under 150 | 18 | 11.9 | 1.51 | 0.059 |
| hp | B | yeast | real, membrane pairs | 10 | pooled | 508 | 255.5 | 1.99 | 3.9e-44 |
| hp | B | yeast | real, membrane pairs | 10 | under 150 | 77 | 44.6 | 1.73 | 6.5e-06 |
| hp | B | yeast | real, membrane pairs | 10 | 150 to 299 | 127 | 76.9 | 1.65 | 1.1e-07 |
| hp | B | yeast | real, membrane pairs | 10 | 300 to 499 | 235 | 89.6 | 2.62 | 2.3e-37 |
| hp | B | yeast | real, membrane pairs | 10 | 500 and more | 69 | 44.4 | 1.55 | 0.00039 |
| hp | B | yeast | real, membrane pairs | 1 | pooled | 43 | 25.6 | 1.68 | 0.001 |
| hp | B | yeast | real, membrane pairs | 1 | under 150 | 11 | 4.5 | 2.47 | 0.0062 |
| hp | B | yeast | real, membrane pairs | 1 | 300 to 499 | 22 | 9.0 | 2.46 | 0.00016 |
| hp | B | yeast | real, membrane pairs | 1 | 500 and more | 6 | 4.4 | 1.35 | 0.29 |
| hp | B | yeast | real, membrane pairs | 0.1 | under 150 | 1 | 0.4 | 2.24 | 0.36 |
| hp | B | yeast | real, membrane pairs | 0.1 | 150 to 299 | 1 | 0.8 | 1.30 | 0.54 |
| hp | C | ecoli | random | 0.1 | 300 to 499 | 23 | 16.8 | 1.37 | 0.087 |
| hp | C | ecoli | real, membrane pairs | 10 | pooled | 467 | 313.9 | 1.49 | 4.7e-16 |
| hp | C | ecoli | real, membrane pairs | 10 | 150 to 299 | 85 | 63.1 | 1.35 | 0.005 |
| hp | C | ecoli | real, membrane pairs | 10 | 300 to 499 | 118 | 76.0 | 1.55 | 5e-06 |
| hp | C | ecoli | real, membrane pairs | 10 | 500 and more | 226 | 111.4 | 2.03 | 1.1e-21 |
| hp | C | ecoli | real, membrane pairs | 1 | pooled | 51 | 31.4 | 1.62 | 0.0008 |
| hp | C | ecoli | real, membrane pairs | 1 | 300 to 499 | 18 | 7.6 | 2.37 | 0.00092 |
| hp | C | ecoli | real, membrane pairs | 1 | 500 and more | 27 | 11.1 | 2.42 | 4e-05 |
| hp | C | ecoli | real, membrane pairs | 0.1 | pooled | 6 | 3.1 | 1.91 | 0.099 |
| hp | C | ecoli | real, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| hp | C | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 3 | 0.8 | 3.95 | 0.042 |
| hp | C | ecoli | real, membrane pairs | 0.1 | 500 and more | 2 | 1.1 | 1.80 | 0.31 |
| hp | C | yeast | shuffled | 0.1 | under 150 | 18 | 11.9 | 1.51 | 0.059 |
| hp | C | yeast | reversed real | 10 | 500 and more | 855 | 650.0 | 1.32 | 9.7e-15 |
| hp | C | yeast | real, membrane pairs | 10 | pooled | 393 | 255.5 | 1.54 | 9.6e-16 |
| hp | C | yeast | real, membrane pairs | 10 | 150 to 299 | 106 | 76.9 | 1.38 | 0.00096 |
| hp | C | yeast | real, membrane pairs | 10 | 300 to 499 | 179 | 89.6 | 2.00 | 6.3e-17 |
| hp | C | yeast | real, membrane pairs | 1 | pooled | 36 | 25.6 | 1.41 | 0.029 |
| hp | C | yeast | real, membrane pairs | 1 | under 150 | 7 | 4.5 | 1.57 | 0.16 |
| hp | C | yeast | real, membrane pairs | 1 | 300 to 499 | 19 | 9.0 | 2.12 | 0.0023 |
| hp | C | yeast | real, membrane pairs | 0.1 | 150 to 299 | 1 | 0.8 | 1.30 | 0.54 |
| hp | C | yeast | real, membrane pairs | 0.1 | 500 and more | 1 | 0.4 | 2.25 | 0.36 |
| hp | D | ecoli | random | 0.1 | 300 to 499 | 23 | 16.8 | 1.37 | 0.087 |
| hp | D | ecoli | real, membrane pairs | 1 | 300 to 499 | 16 | 7.6 | 2.10 | 0.0052 |
| hp | D | ecoli | real, membrane pairs | 0.1 | pooled | 4 | 3.1 | 1.27 | 0.38 |
| hp | D | ecoli | real, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| hp | D | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| hp | D | yeast | shuffled | 0.1 | under 150 | 18 | 11.9 | 1.51 | 0.059 |
| hp | D | yeast | real, membrane pairs | 0.1 | 150 to 299 | 1 | 0.8 | 1.30 | 0.54 |
| hp | D | yeast | real, membrane pairs | 0.1 | 500 and more | 1 | 0.4 | 2.25 | 0.36 |

## Known-answer control, random queries on random databases

| alphabet | database | E ≤ | group | pairs A | pairs B | pairs C | pairs D | A | B | C | D | within 5% |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gbmr4 | ecoli | 10 | pooled | 5218 | 5289 | 5303 | 5222 | 0.947 | 0.960 | 0.962 | 0.948 | yes |
| gbmr4 | ecoli | 10 | under 150 | 854 | 908 | 910 | 855 | 0.718 | 0.763 | 0.765 | 0.719 | yes |
| gbmr4 | ecoli | 10 | 150 to 299 | 1880 | 1928 | 1930 | 1877 | 0.945 | 0.969 | 0.970 | 0.943 | yes |
| gbmr4 | ecoli | 10 | 300 to 499 | 1744 | 1722 | 1733 | 1749 | 1.038 | 1.025 | 1.032 | 1.041 | yes |
| gbmr4 | ecoli | 10 | 500 and more | 740 | 731 | 730 | 741 | 1.139 | 1.125 | 1.123 | 1.140 | yes |
| gbmr4 | ecoli | 1 | pooled | 570 | 578 | 564 | 559 | 1.034 | 1.049 | 1.024 | 1.014 | yes |
| gbmr4 | ecoli | 1 | under 150 | 87 | 97 | 94 | 87 | 0.731 | 0.815 | 0.790 | 0.731 | yes |
| gbmr4 | ecoli | 1 | 150 to 299 | 215 | 217 | 214 | 212 | 1.080 | 1.091 | 1.075 | 1.065 | yes |
| gbmr4 | ecoli | 1 | 300 to 499 | 186 | 184 | 177 | 180 | 1.107 | 1.095 | 1.054 | 1.071 | yes |
| gbmr4 | ecoli | 1 | 500 and more | 82 | 80 | 79 | 80 | 1.262 | 1.231 | 1.215 | 1.231 | yes |
| gbmr4 | ecoli | 0.1 | pooled | 73 | 73 | 71 | 71 | 1.325 | 1.325 | 1.289 | 1.289 | yes |
| gbmr4 | ecoli | 0.1 | under 150 | 8 | 8 | 9 | 8 | 0.672 | 0.672 | 0.756 | 0.672 | NO |
| gbmr4 | ecoli | 0.1 | 150 to 299 | 25 | 25 | 24 | 25 | 1.256 | 1.256 | 1.206 | 1.256 | yes |
| gbmr4 | ecoli | 0.1 | 300 to 499 | 26 | 26 | 25 | 25 | 1.548 | 1.548 | 1.488 | 1.488 | yes |
| gbmr4 | ecoli | 0.1 | 500 and more | 14 | 14 | 13 | 13 | 2.154 | 2.154 | 2.000 | 2.000 | NO |
| gbmr4 | yeast | 10 | pooled | 4438 | 4720 | 4781 | 4551 | 0.805 | 0.857 | 0.868 | 0.826 | yes |
| gbmr4 | yeast | 10 | under 150 | 777 | 847 | 841 | 793 | 0.653 | 0.712 | 0.707 | 0.666 | yes |
| gbmr4 | yeast | 10 | 150 to 299 | 1723 | 1829 | 1854 | 1759 | 0.866 | 0.919 | 0.932 | 0.884 | yes |
| gbmr4 | yeast | 10 | 300 to 499 | 1378 | 1451 | 1470 | 1412 | 0.820 | 0.864 | 0.875 | 0.841 | yes |
| gbmr4 | yeast | 10 | 500 and more | 560 | 593 | 616 | 587 | 0.862 | 0.912 | 0.948 | 0.903 | yes |
| gbmr4 | yeast | 1 | pooled | 372 | 428 | 433 | 379 | 0.675 | 0.777 | 0.786 | 0.688 | yes |
| gbmr4 | yeast | 1 | under 150 | 62 | 76 | 76 | 62 | 0.521 | 0.639 | 0.639 | 0.521 | yes |
| gbmr4 | yeast | 1 | 150 to 299 | 153 | 176 | 179 | 158 | 0.769 | 0.884 | 0.899 | 0.794 | yes |
| gbmr4 | yeast | 1 | 300 to 499 | 120 | 137 | 138 | 121 | 0.714 | 0.816 | 0.821 | 0.720 | yes |
| gbmr4 | yeast | 1 | 500 and more | 37 | 39 | 40 | 38 | 0.569 | 0.600 | 0.615 | 0.585 | yes |
| gbmr4 | yeast | 0.1 | pooled | 34 | 41 | 39 | 33 | 0.617 | 0.744 | 0.708 | 0.599 | yes |
| gbmr4 | yeast | 0.1 | under 150 | 7 | 9 | 9 | 7 | 0.588 | 0.756 | 0.756 | 0.588 | yes |
| gbmr4 | yeast | 0.1 | 150 to 299 | 12 | 14 | 14 | 13 | 0.603 | 0.704 | 0.704 | 0.653 | NO |
| gbmr4 | yeast | 0.1 | 300 to 499 | 13 | 15 | 13 | 11 | 0.774 | 0.893 | 0.774 | 0.655 | NO |
| gbmr4 | yeast | 0.1 | 500 and more | 2 | 3 | 3 | 2 | 0.308 | 0.462 | 0.462 | 0.308 | yes |
| hp | ecoli | 10 | pooled | 4838 | 4821 | 4857 | 4873 | 0.878 | 0.875 | 0.881 | 0.884 | yes |
| hp | ecoli | 10 | under 150 | 623 | 648 | 655 | 627 | 0.523 | 0.544 | 0.550 | 0.527 | yes |
| hp | ecoli | 10 | 150 to 299 | 1825 | 1812 | 1820 | 1835 | 0.917 | 0.911 | 0.915 | 0.922 | yes |
| hp | ecoli | 10 | 300 to 499 | 1649 | 1637 | 1660 | 1677 | 0.982 | 0.974 | 0.988 | 0.998 | yes |
| hp | ecoli | 10 | 500 and more | 741 | 724 | 722 | 734 | 1.140 | 1.114 | 1.111 | 1.129 | yes |
| hp | ecoli | 1 | pooled | 477 | 484 | 497 | 480 | 0.866 | 0.878 | 0.902 | 0.871 | yes |
| hp | ecoli | 1 | under 150 | 56 | 56 | 68 | 61 | 0.471 | 0.471 | 0.571 | 0.513 | NO |
| hp | ecoli | 1 | 150 to 299 | 182 | 184 | 187 | 180 | 0.915 | 0.925 | 0.940 | 0.904 | yes |
| hp | ecoli | 1 | 300 to 499 | 167 | 168 | 169 | 165 | 0.994 | 1.000 | 1.006 | 0.982 | yes |
| hp | ecoli | 1 | 500 and more | 72 | 76 | 73 | 74 | 1.108 | 1.169 | 1.123 | 1.139 | yes |
| hp | ecoli | 0.1 | pooled | 56 | 57 | 56 | 54 | 1.016 | 1.034 | 1.016 | 0.980 | yes |
| hp | ecoli | 0.1 | under 150 | 4 | 6 | 7 | 5 | 0.336 | 0.504 | 0.588 | 0.420 | NO |
| hp | ecoli | 0.1 | 150 to 299 | 21 | 21 | 21 | 21 | 1.055 | 1.055 | 1.055 | 1.055 | yes |
| hp | ecoli | 0.1 | 300 to 499 | 24 | 23 | 23 | 23 | 1.429 | 1.369 | 1.369 | 1.369 | yes |
| hp | ecoli | 0.1 | 500 and more | 7 | 7 | 5 | 5 | 1.077 | 1.077 | 0.769 | 0.769 | NO |
| hp | yeast | 10 | pooled | 3777 | 4992 | 4902 | 3732 | 0.685 | 0.906 | 0.890 | 0.677 | yes |
| hp | yeast | 10 | under 150 | 470 | 650 | 638 | 475 | 0.395 | 0.546 | 0.536 | 0.399 | yes |
| hp | yeast | 10 | 150 to 299 | 1441 | 1867 | 1833 | 1403 | 0.724 | 0.938 | 0.921 | 0.705 | yes |
| hp | yeast | 10 | 300 to 499 | 1319 | 1753 | 1721 | 1304 | 0.785 | 1.044 | 1.024 | 0.776 | yes |
| hp | yeast | 10 | 500 and more | 547 | 722 | 710 | 550 | 0.842 | 1.111 | 1.092 | 0.846 | yes |
| hp | yeast | 1 | pooled | 289 | 436 | 452 | 308 | 0.524 | 0.791 | 0.820 | 0.559 | NO |
| hp | yeast | 1 | under 150 | 32 | 48 | 51 | 33 | 0.269 | 0.403 | 0.429 | 0.277 | NO |
| hp | yeast | 1 | 150 to 299 | 119 | 170 | 171 | 118 | 0.598 | 0.854 | 0.859 | 0.593 | yes |
| hp | yeast | 1 | 300 to 499 | 93 | 153 | 158 | 104 | 0.554 | 0.911 | 0.941 | 0.619 | NO |
| hp | yeast | 1 | 500 and more | 45 | 65 | 72 | 53 | 0.692 | 1.000 | 1.108 | 0.815 | NO |
| hp | yeast | 0.1 | pooled | 24 | 34 | 33 | 25 | 0.436 | 0.617 | 0.599 | 0.454 | yes |
| hp | yeast | 0.1 | under 150 | 0 | 2 | 2 | 1 | 0.000 | 0.168 | 0.168 | 0.084 | NO |
| hp | yeast | 0.1 | 150 to 299 | 9 | 12 | 12 | 9 | 0.452 | 0.603 | 0.603 | 0.452 | yes |
| hp | yeast | 0.1 | 300 to 499 | 9 | 14 | 13 | 9 | 0.536 | 0.833 | 0.774 | 0.536 | NO |
| hp | yeast | 0.1 | 500 and more | 6 | 6 | 6 | 6 | 0.923 | 0.923 | 0.923 | 0.923 | yes |

Largest gap where both searches found pairs: 0.286.

## Table 1: A is before; B, C and D are after

| setting | database | query kind | E ≤ | group | queries | pairs A | pairs B | pairs C | pairs D | A | B | C | D | closer to 1 than A: B, C, D |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| gbmr4 | ecoli | random | 10 | pooled | 551 | 5218 | 5289 | 5303 | 5222 | 0.95 | 0.96 | 0.96 | 0.95 | yes, yes, yes |
| gbmr4 | ecoli | random | 10 | under 150 | 119 | 854 | 908 | 910 | 855 | 0.72 | 0.76 | 0.76 | 0.72 | yes, yes, yes |
| gbmr4 | ecoli | random | 10 | 150 to 299 | 199 | 1880 | 1928 | 1930 | 1877 | 0.94 | 0.97 | 0.97 | 0.94 | yes, yes, no |
| gbmr4 | ecoli | random | 10 | 300 to 499 | 168 | 1744 | 1722 | 1733 | 1749 | 1.04 | 1.02 | 1.03 | 1.04 | yes, yes, no |
| gbmr4 | ecoli | random | 10 | 500 and more | 65 | 740 | 731 | 730 | 741 | 1.14 | 1.12 | 1.12 | 1.14 | yes, yes, no |
| gbmr4 | ecoli | random | 1 | pooled | 551 | 570 | 578 | 564 | 559 | 1.03 | 1.05 | 1.02 | 1.01 | no, yes, yes |
| gbmr4 | ecoli | random | 1 | under 150 | 119 | 87 | 97 | 94 | 87 | 0.73 | 0.82 | 0.79 | 0.73 | yes, yes, same |
| gbmr4 | ecoli | random | 1 | 150 to 299 | 199 | 215 | 217 | 214 | 212 | 1.08 | 1.09 | 1.08 | 1.07 | no, yes, yes |
| gbmr4 | ecoli | random | 1 | 300 to 499 | 168 | 186 | 184 | 177 | 180 | 1.11 | 1.10 | 1.05 | 1.07 | yes, yes, yes |
| gbmr4 | ecoli | random | 1 | 500 and more | 65 | 82 | 80 | 79 | 80 | 1.26 | 1.23 | 1.22 | 1.23 | yes, yes, yes |
| gbmr4 | ecoli | random | 0.1 | pooled | 551 | 73 | 73 | 71 | 71 | 1.32 | 1.32 | 1.29 | 1.29 | same, yes, yes |
| gbmr4 | ecoli | random | 0.1 | under 150 | 119 | 8 | 8 | 9 | 8 | 0.67 | 0.67 | 0.76 | 0.67 | same, yes, same |
| gbmr4 | ecoli | random | 0.1 | 150 to 299 | 199 | 25 | 25 | 24 | 25 | 1.26 | 1.26 | 1.21 | 1.26 | same, yes, same |
| gbmr4 | ecoli | random | 0.1 | 300 to 499 | 168 | 26 | 26 | 25 | 25 | 1.55 | 1.55 | 1.49 | 1.49 | same, yes, yes |
| gbmr4 | ecoli | random | 0.1 | 500 and more | 65 | 14 | 14 | 13 | 13 | 2.15 | 2.15 | 2.00 | 2.00 | same, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 10 | pooled | 551 | 3728 | 3837 | 4019 | 3753 | 0.68 | 0.70 | 0.73 | 0.68 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 10 | under 150 | 119 | 689 | 742 | 735 | 704 | 0.58 | 0.62 | 0.62 | 0.59 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 10 | 150 to 299 | 199 | 1412 | 1439 | 1490 | 1407 | 0.71 | 0.72 | 0.75 | 0.71 | yes, yes, no |
| gbmr4 | ecoli | shuffled, own species | 10 | 300 to 499 | 168 | 1176 | 1195 | 1274 | 1180 | 0.70 | 0.71 | 0.76 | 0.70 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 10 | 500 and more | 65 | 451 | 461 | 520 | 462 | 0.69 | 0.71 | 0.80 | 0.71 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 1 | pooled | 551 | 268 | 294 | 363 | 281 | 0.49 | 0.53 | 0.66 | 0.51 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 1 | under 150 | 119 | 48 | 58 | 65 | 52 | 0.40 | 0.49 | 0.55 | 0.44 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 1 | 150 to 299 | 199 | 89 | 97 | 122 | 93 | 0.45 | 0.49 | 0.61 | 0.47 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 1 | 300 to 499 | 168 | 100 | 107 | 132 | 104 | 0.60 | 0.64 | 0.79 | 0.62 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 1 | 500 and more | 65 | 31 | 32 | 44 | 32 | 0.48 | 0.49 | 0.68 | 0.49 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 0.1 | pooled | 551 | 24 | 27 | 40 | 26 | 0.44 | 0.49 | 0.73 | 0.47 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 0.1 | under 150 | 119 | 5 | 6 | 7 | 5 | 0.42 | 0.50 | 0.59 | 0.42 | yes, yes, same |
| gbmr4 | ecoli | shuffled, own species | 0.1 | 150 to 299 | 199 | 11 | 12 | 17 | 13 | 0.55 | 0.60 | 0.85 | 0.65 | yes, yes, yes |
| gbmr4 | ecoli | shuffled, own species | 0.1 | 300 to 499 | 168 | 6 | 7 | 12 | 6 | 0.36 | 0.42 | 0.71 | 0.36 | yes, yes, same |
| gbmr4 | ecoli | shuffled, own species | 0.1 | 500 and more | 65 | 2 | 2 | 4 | 2 | 0.31 | 0.31 | 0.62 | 0.31 | same, yes, same |
| gbmr4 | ecoli | shuffled | 10 | pooled | 759 | 5179 | 5778 | 6166 | 5195 | 0.68 | 0.76 | 0.81 | 0.68 | yes, yes, yes |
| gbmr4 | ecoli | shuffled | 10 | under 150 | 119 | 716 | 865 | 809 | 707 | 0.60 | 0.73 | 0.68 | 0.59 | yes, yes, no |
| gbmr4 | ecoli | shuffled | 10 | 150 to 299 | 152 | 1040 | 1166 | 1229 | 1060 | 0.68 | 0.77 | 0.81 | 0.70 | yes, yes, yes |
| gbmr4 | ecoli | shuffled | 10 | 300 to 499 | 195 | 1341 | 1457 | 1549 | 1341 | 0.69 | 0.75 | 0.79 | 0.69 | yes, yes, same |
| gbmr4 | ecoli | shuffled | 10 | 500 and more | 293 | 2082 | 2290 | 2579 | 2087 | 0.71 | 0.78 | 0.88 | 0.71 | yes, yes, yes |
| gbmr4 | ecoli | shuffled | 1 | pooled | 759 | 379 | 448 | 569 | 370 | 0.50 | 0.59 | 0.75 | 0.49 | yes, yes, no |
| gbmr4 | ecoli | shuffled | 1 | under 150 | 119 | 59 | 73 | 84 | 54 | 0.50 | 0.61 | 0.71 | 0.45 | yes, yes, no |
| gbmr4 | ecoli | shuffled | 1 | 150 to 299 | 152 | 74 | 90 | 124 | 78 | 0.49 | 0.59 | 0.82 | 0.51 | yes, yes, yes |
| gbmr4 | ecoli | shuffled | 1 | 300 to 499 | 195 | 92 | 107 | 135 | 93 | 0.47 | 0.55 | 0.69 | 0.48 | yes, yes, yes |
| gbmr4 | ecoli | shuffled | 1 | 500 and more | 293 | 154 | 178 | 226 | 145 | 0.53 | 0.61 | 0.77 | 0.49 | yes, yes, no |
| gbmr4 | ecoli | shuffled | 0.1 | pooled | 759 | 29 | 44 | 55 | 30 | 0.38 | 0.58 | 0.72 | 0.40 | yes, yes, yes |
| gbmr4 | ecoli | shuffled | 0.1 | under 150 | 119 | 9 | 13 | 17 | 8 | 0.76 | 1.09 | 1.43 | 0.67 | yes, no, no |
| gbmr4 | ecoli | shuffled | 0.1 | 150 to 299 | 152 | 3 | 6 | 9 | 3 | 0.20 | 0.39 | 0.59 | 0.20 | yes, yes, same |
| gbmr4 | ecoli | shuffled | 0.1 | 300 to 499 | 195 | 8 | 12 | 13 | 10 | 0.41 | 0.62 | 0.67 | 0.51 | yes, yes, yes |
| gbmr4 | ecoli | shuffled | 0.1 | 500 and more | 293 | 9 | 13 | 16 | 9 | 0.31 | 0.44 | 0.55 | 0.31 | yes, yes, same |
| gbmr4 | ecoli | reversed real | 10 | pooled | 759 | 5518 | 6191 | 6193 | 5247 | 0.73 | 0.82 | 0.82 | 0.69 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 10 | under 150 | 119 | 768 | 923 | 816 | 738 | 0.65 | 0.78 | 0.69 | 0.62 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 10 | 150 to 299 | 152 | 1137 | 1266 | 1233 | 1085 | 0.75 | 0.83 | 0.81 | 0.71 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 10 | 300 to 499 | 195 | 1487 | 1627 | 1699 | 1451 | 0.76 | 0.83 | 0.87 | 0.74 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 10 | 500 and more | 293 | 2126 | 2375 | 2445 | 1973 | 0.73 | 0.81 | 0.83 | 0.67 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 1 | pooled | 759 | 437 | 511 | 605 | 406 | 0.58 | 0.67 | 0.80 | 0.53 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 1 | under 150 | 119 | 56 | 72 | 86 | 54 | 0.47 | 0.60 | 0.72 | 0.45 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 1 | 150 to 299 | 152 | 88 | 101 | 116 | 84 | 0.58 | 0.66 | 0.76 | 0.55 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 1 | 300 to 499 | 195 | 126 | 148 | 169 | 119 | 0.65 | 0.76 | 0.87 | 0.61 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 1 | 500 and more | 293 | 167 | 190 | 234 | 149 | 0.57 | 0.65 | 0.80 | 0.51 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 0.1 | pooled | 759 | 41 | 53 | 54 | 26 | 0.54 | 0.70 | 0.71 | 0.34 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 0.1 | under 150 | 119 | 0 | 2 | 4 | 0 | 0.00 | 0.17 | 0.34 | 0.00 | yes, yes, same |
| gbmr4 | ecoli | reversed real | 0.1 | 150 to 299 | 152 | 6 | 8 | 7 | 5 | 0.39 | 0.53 | 0.46 | 0.33 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 0.1 | 300 to 499 | 195 | 13 | 17 | 20 | 10 | 0.67 | 0.87 | 1.03 | 0.51 | yes, yes, no |
| gbmr4 | ecoli | reversed real | 0.1 | 500 and more | 293 | 22 | 26 | 23 | 11 | 0.75 | 0.89 | 0.79 | 0.38 | yes, yes, no |
| gbmr4 | ecoli | real, membrane pairs | 10 | pooled | 759 | 241 | 269 | 258 | 213 | 0.77 | 0.86 | 0.82 | 0.68 | yes, yes, no |
| gbmr4 | ecoli | real, membrane pairs | 10 | under 150 | 119 | 45 | 52 | 42 | 37 | 0.71 | 0.82 | 0.66 | 0.58 | yes, no, no |
| gbmr4 | ecoli | real, membrane pairs | 10 | 150 to 299 | 152 | 46 | 54 | 47 | 37 | 0.73 | 0.86 | 0.74 | 0.59 | yes, yes, no |
| gbmr4 | ecoli | real, membrane pairs | 10 | 300 to 499 | 195 | 61 | 62 | 59 | 57 | 0.80 | 0.82 | 0.78 | 0.75 | yes, no, no |
| gbmr4 | ecoli | real, membrane pairs | 10 | 500 and more | 293 | 89 | 101 | 110 | 82 | 0.80 | 0.91 | 0.99 | 0.74 | yes, yes, no |
| gbmr4 | ecoli | real, membrane pairs | 1 | pooled | 759 | 18 | 23 | 24 | 15 | 0.57 | 0.73 | 0.76 | 0.48 | yes, yes, no |
| gbmr4 | ecoli | real, membrane pairs | 1 | under 150 | 119 | 4 | 8 | 5 | 3 | 0.63 | 1.26 | 0.79 | 0.47 | yes, yes, no |
| gbmr4 | ecoli | real, membrane pairs | 1 | 150 to 299 | 152 | 3 | 4 | 4 | 2 | 0.48 | 0.63 | 0.63 | 0.32 | yes, yes, no |
| gbmr4 | ecoli | real, membrane pairs | 1 | 300 to 499 | 195 | 4 | 4 | 6 | 4 | 0.53 | 0.53 | 0.79 | 0.53 | same, yes, same |
| gbmr4 | ecoli | real, membrane pairs | 1 | 500 and more | 293 | 7 | 7 | 9 | 6 | 0.63 | 0.63 | 0.81 | 0.54 | same, yes, no |
| gbmr4 | ecoli | real, membrane pairs | 0.1 | pooled | 759 | 4 | 6 | 7 | 4 | 1.27 | 1.91 | 2.23 | 1.27 | no, no, same |
| gbmr4 | ecoli | real, membrane pairs | 0.1 | under 150 | 119 | 0 | 1 | 1 | 0 | 0.00 | 1.58 | 1.58 | 0.00 | yes, yes, same |
| gbmr4 | ecoli | real, membrane pairs | 0.1 | 150 to 299 | 152 | 0 | 0 | 0 | 0 | 0.00 | 0.00 | 0.00 | 0.00 | same, same, same |
| gbmr4 | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 195 | 2 | 2 | 3 | 2 | 2.63 | 2.63 | 3.95 | 2.63 | same, no, same |
| gbmr4 | ecoli | real, membrane pairs | 0.1 | 500 and more | 293 | 2 | 3 | 3 | 2 | 1.80 | 2.69 | 2.69 | 1.80 | no, no, same |
| gbmr4 | ecoli | real, other pairs | 10 | pooled | 759 | 5443 | 6086 | 6143 | 5221 | 0.75 | 0.84 | 0.85 | 0.72 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 10 | under 150 | 119 | 730 | 845 | 779 | 699 | 0.65 | 0.75 | 0.69 | 0.62 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 10 | 150 to 299 | 152 | 1123 | 1270 | 1204 | 1075 | 0.77 | 0.88 | 0.83 | 0.74 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 10 | 300 to 499 | 195 | 1466 | 1595 | 1681 | 1448 | 0.79 | 0.86 | 0.90 | 0.78 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 10 | 500 and more | 293 | 2124 | 2376 | 2479 | 1999 | 0.76 | 0.85 | 0.89 | 0.72 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 1 | pooled | 759 | 469 | 545 | 632 | 437 | 0.65 | 0.75 | 0.87 | 0.60 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 1 | under 150 | 119 | 65 | 81 | 89 | 69 | 0.58 | 0.72 | 0.79 | 0.61 | yes, yes, yes |
| gbmr4 | ecoli | real, other pairs | 1 | 150 to 299 | 152 | 84 | 102 | 122 | 82 | 0.58 | 0.70 | 0.84 | 0.57 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 1 | 300 to 499 | 195 | 123 | 141 | 167 | 114 | 0.66 | 0.76 | 0.90 | 0.61 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 1 | 500 and more | 293 | 197 | 221 | 254 | 172 | 0.71 | 0.79 | 0.91 | 0.62 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 0.1 | pooled | 759 | 47 | 57 | 61 | 34 | 0.65 | 0.79 | 0.84 | 0.47 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 0.1 | under 150 | 119 | 6 | 7 | 10 | 6 | 0.53 | 0.62 | 0.89 | 0.53 | yes, yes, same |
| gbmr4 | ecoli | real, other pairs | 0.1 | 150 to 299 | 152 | 6 | 7 | 8 | 6 | 0.41 | 0.48 | 0.55 | 0.41 | yes, yes, same |
| gbmr4 | ecoli | real, other pairs | 0.1 | 300 to 499 | 195 | 10 | 14 | 14 | 7 | 0.54 | 0.75 | 0.75 | 0.38 | yes, yes, no |
| gbmr4 | ecoli | real, other pairs | 0.1 | 500 and more | 293 | 25 | 29 | 29 | 15 | 0.90 | 1.04 | 1.04 | 0.54 | yes, yes, no |
| gbmr4 | yeast | random | 10 | pooled | 551 | 4438 | 4720 | 4781 | 4551 | 0.81 | 0.86 | 0.87 | 0.83 | yes, yes, yes |
| gbmr4 | yeast | random | 10 | under 150 | 119 | 777 | 847 | 841 | 793 | 0.65 | 0.71 | 0.71 | 0.67 | yes, yes, yes |
| gbmr4 | yeast | random | 10 | 150 to 299 | 199 | 1723 | 1829 | 1854 | 1759 | 0.87 | 0.92 | 0.93 | 0.88 | yes, yes, yes |
| gbmr4 | yeast | random | 10 | 300 to 499 | 168 | 1378 | 1451 | 1470 | 1412 | 0.82 | 0.86 | 0.88 | 0.84 | yes, yes, yes |
| gbmr4 | yeast | random | 10 | 500 and more | 65 | 560 | 593 | 616 | 587 | 0.86 | 0.91 | 0.95 | 0.90 | yes, yes, yes |
| gbmr4 | yeast | random | 1 | pooled | 551 | 372 | 428 | 433 | 379 | 0.68 | 0.78 | 0.79 | 0.69 | yes, yes, yes |
| gbmr4 | yeast | random | 1 | under 150 | 119 | 62 | 76 | 76 | 62 | 0.52 | 0.64 | 0.64 | 0.52 | yes, yes, same |
| gbmr4 | yeast | random | 1 | 150 to 299 | 199 | 153 | 176 | 179 | 158 | 0.77 | 0.88 | 0.90 | 0.79 | yes, yes, yes |
| gbmr4 | yeast | random | 1 | 300 to 499 | 168 | 120 | 137 | 138 | 121 | 0.71 | 0.82 | 0.82 | 0.72 | yes, yes, yes |
| gbmr4 | yeast | random | 1 | 500 and more | 65 | 37 | 39 | 40 | 38 | 0.57 | 0.60 | 0.62 | 0.58 | yes, yes, yes |
| gbmr4 | yeast | random | 0.1 | pooled | 551 | 34 | 41 | 39 | 33 | 0.62 | 0.74 | 0.71 | 0.60 | yes, yes, no |
| gbmr4 | yeast | random | 0.1 | under 150 | 119 | 7 | 9 | 9 | 7 | 0.59 | 0.76 | 0.76 | 0.59 | yes, yes, same |
| gbmr4 | yeast | random | 0.1 | 150 to 299 | 199 | 12 | 14 | 14 | 13 | 0.60 | 0.70 | 0.70 | 0.65 | yes, yes, yes |
| gbmr4 | yeast | random | 0.1 | 300 to 499 | 168 | 13 | 15 | 13 | 11 | 0.77 | 0.89 | 0.77 | 0.65 | yes, same, no |
| gbmr4 | yeast | random | 0.1 | 500 and more | 65 | 2 | 3 | 3 | 2 | 0.31 | 0.46 | 0.46 | 0.31 | yes, yes, same |
| gbmr4 | yeast | shuffled | 10 | pooled | 551 | 3390 | 3437 | 3805 | 3798 | 0.62 | 0.62 | 0.69 | 0.69 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 10 | under 150 | 119 | 571 | 618 | 709 | 654 | 0.48 | 0.52 | 0.60 | 0.55 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 10 | 150 to 299 | 199 | 1226 | 1230 | 1379 | 1383 | 0.62 | 0.62 | 0.69 | 0.69 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 10 | 300 to 499 | 168 | 1140 | 1150 | 1220 | 1243 | 0.68 | 0.68 | 0.73 | 0.74 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 10 | 500 and more | 65 | 453 | 439 | 497 | 518 | 0.70 | 0.68 | 0.76 | 0.80 | no, yes, yes |
| gbmr4 | yeast | shuffled | 1 | pooled | 551 | 313 | 333 | 356 | 373 | 0.57 | 0.60 | 0.65 | 0.68 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 1 | under 150 | 119 | 67 | 71 | 74 | 71 | 0.56 | 0.60 | 0.62 | 0.60 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 1 | 150 to 299 | 199 | 114 | 119 | 141 | 143 | 0.57 | 0.60 | 0.71 | 0.72 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 1 | 300 to 499 | 168 | 88 | 100 | 94 | 105 | 0.52 | 0.60 | 0.56 | 0.62 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 1 | 500 and more | 65 | 44 | 43 | 47 | 54 | 0.68 | 0.66 | 0.72 | 0.83 | no, yes, yes |
| gbmr4 | yeast | shuffled | 0.1 | pooled | 551 | 38 | 39 | 39 | 41 | 0.69 | 0.71 | 0.71 | 0.74 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 0.1 | under 150 | 119 | 8 | 8 | 6 | 6 | 0.67 | 0.67 | 0.50 | 0.50 | same, no, no |
| gbmr4 | yeast | shuffled | 0.1 | 150 to 299 | 199 | 15 | 16 | 19 | 19 | 0.75 | 0.80 | 0.95 | 0.95 | yes, yes, yes |
| gbmr4 | yeast | shuffled | 0.1 | 300 to 499 | 168 | 12 | 13 | 11 | 12 | 0.71 | 0.77 | 0.65 | 0.71 | yes, no, same |
| gbmr4 | yeast | shuffled | 0.1 | 500 and more | 65 | 3 | 2 | 3 | 4 | 0.46 | 0.31 | 0.46 | 0.62 | no, same, yes |
| gbmr4 | yeast | reversed real | 10 | pooled | 551 | 3586 | 3697 | 4061 | 4140 | 0.65 | 0.67 | 0.74 | 0.75 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 10 | under 150 | 119 | 679 | 724 | 768 | 759 | 0.57 | 0.61 | 0.65 | 0.64 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 10 | 150 to 299 | 199 | 1240 | 1242 | 1452 | 1498 | 0.62 | 0.62 | 0.73 | 0.75 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 10 | 300 to 499 | 168 | 1168 | 1225 | 1278 | 1298 | 0.70 | 0.73 | 0.76 | 0.77 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 10 | 500 and more | 65 | 499 | 506 | 563 | 585 | 0.77 | 0.78 | 0.87 | 0.90 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 1 | pooled | 551 | 400 | 412 | 420 | 444 | 0.73 | 0.75 | 0.76 | 0.81 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 1 | under 150 | 119 | 80 | 87 | 83 | 79 | 0.67 | 0.73 | 0.70 | 0.66 | yes, yes, no |
| gbmr4 | yeast | reversed real | 1 | 150 to 299 | 199 | 124 | 124 | 142 | 147 | 0.62 | 0.62 | 0.71 | 0.74 | same, yes, yes |
| gbmr4 | yeast | reversed real | 1 | 300 to 499 | 168 | 150 | 154 | 144 | 161 | 0.89 | 0.92 | 0.86 | 0.96 | yes, no, yes |
| gbmr4 | yeast | reversed real | 1 | 500 and more | 65 | 46 | 47 | 51 | 57 | 0.71 | 0.72 | 0.78 | 0.88 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 0.1 | pooled | 551 | 66 | 64 | 45 | 51 | 1.20 | 1.16 | 0.82 | 0.93 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 0.1 | under 150 | 119 | 6 | 6 | 6 | 6 | 0.50 | 0.50 | 0.50 | 0.50 | same, same, same |
| gbmr4 | yeast | reversed real | 0.1 | 150 to 299 | 199 | 13 | 12 | 12 | 16 | 0.65 | 0.60 | 0.60 | 0.80 | no, no, yes |
| gbmr4 | yeast | reversed real | 0.1 | 300 to 499 | 168 | 43 | 41 | 22 | 23 | 2.56 | 2.44 | 1.31 | 1.37 | yes, yes, yes |
| gbmr4 | yeast | reversed real | 0.1 | 500 and more | 65 | 4 | 5 | 5 | 6 | 0.62 | 0.77 | 0.77 | 0.92 | yes, yes, yes |
| gbmr4 | yeast | real, membrane pairs | 10 | pooled | 551 | 155 | 169 | 156 | 152 | 0.61 | 0.66 | 0.61 | 0.59 | yes, yes, no |
| gbmr4 | yeast | real, membrane pairs | 10 | under 150 | 119 | 11 | 15 | 17 | 13 | 0.25 | 0.34 | 0.38 | 0.29 | yes, yes, yes |
| gbmr4 | yeast | real, membrane pairs | 10 | 150 to 299 | 199 | 42 | 44 | 41 | 40 | 0.55 | 0.57 | 0.53 | 0.52 | yes, no, no |
| gbmr4 | yeast | real, membrane pairs | 10 | 300 to 499 | 168 | 69 | 76 | 66 | 63 | 0.77 | 0.85 | 0.74 | 0.70 | yes, no, no |
| gbmr4 | yeast | real, membrane pairs | 10 | 500 and more | 65 | 33 | 34 | 32 | 36 | 0.74 | 0.77 | 0.72 | 0.81 | yes, no, yes |
| gbmr4 | yeast | real, membrane pairs | 1 | pooled | 551 | 20 | 21 | 19 | 17 | 0.78 | 0.82 | 0.74 | 0.67 | yes, no, no |
| gbmr4 | yeast | real, membrane pairs | 1 | under 150 | 119 | 1 | 1 | 1 | 1 | 0.22 | 0.22 | 0.22 | 0.22 | same, same, same |
| gbmr4 | yeast | real, membrane pairs | 1 | 150 to 299 | 199 | 7 | 8 | 8 | 7 | 0.91 | 1.04 | 1.04 | 0.91 | yes, yes, same |
| gbmr4 | yeast | real, membrane pairs | 1 | 300 to 499 | 168 | 10 | 11 | 8 | 7 | 1.12 | 1.23 | 0.89 | 0.78 | no, yes, no |
| gbmr4 | yeast | real, membrane pairs | 1 | 500 and more | 65 | 2 | 1 | 2 | 2 | 0.45 | 0.23 | 0.45 | 0.45 | no, same, same |
| gbmr4 | yeast | real, membrane pairs | 0.1 | pooled | 551 | 3 | 5 | 1 | 1 | 1.17 | 1.96 | 0.39 | 0.39 | no, no, no |
| gbmr4 | yeast | real, membrane pairs | 0.1 | under 150 | 119 | 0 | 0 | 0 | 0 | 0.00 | 0.00 | 0.00 | 0.00 | same, same, same |
| gbmr4 | yeast | real, membrane pairs | 0.1 | 150 to 299 | 199 | 0 | 0 | 0 | 0 | 0.00 | 0.00 | 0.00 | 0.00 | same, same, same |
| gbmr4 | yeast | real, membrane pairs | 0.1 | 300 to 499 | 168 | 3 | 5 | 1 | 1 | 3.35 | 5.58 | 1.12 | 1.12 | no, yes, yes |
| gbmr4 | yeast | real, membrane pairs | 0.1 | 500 and more | 65 | 0 | 0 | 0 | 0 | 0.00 | 0.00 | 0.00 | 0.00 | same, same, same |
| gbmr4 | yeast | real, other pairs | 10 | pooled | 551 | 3533 | 3632 | 3975 | 4075 | 0.68 | 0.70 | 0.76 | 0.78 | yes, yes, yes |
| gbmr4 | yeast | real, other pairs | 10 | under 150 | 119 | 553 | 609 | 664 | 641 | 0.48 | 0.53 | 0.58 | 0.56 | yes, yes, yes |
| gbmr4 | yeast | real, other pairs | 10 | 150 to 299 | 199 | 1446 | 1445 | 1618 | 1654 | 0.76 | 0.76 | 0.85 | 0.87 | no, yes, yes |
| gbmr4 | yeast | real, other pairs | 10 | 300 to 499 | 168 | 1103 | 1138 | 1229 | 1281 | 0.70 | 0.72 | 0.78 | 0.81 | yes, yes, yes |
| gbmr4 | yeast | real, other pairs | 10 | 500 and more | 65 | 431 | 440 | 464 | 499 | 0.72 | 0.73 | 0.77 | 0.83 | yes, yes, yes |
| gbmr4 | yeast | real, other pairs | 1 | pooled | 551 | 345 | 347 | 368 | 382 | 0.66 | 0.66 | 0.71 | 0.73 | yes, yes, yes |
| gbmr4 | yeast | real, other pairs | 1 | under 150 | 119 | 41 | 42 | 42 | 44 | 0.36 | 0.37 | 0.37 | 0.38 | yes, yes, yes |
| gbmr4 | yeast | real, other pairs | 1 | 150 to 299 | 199 | 141 | 142 | 150 | 156 | 0.74 | 0.75 | 0.79 | 0.82 | yes, yes, yes |
| gbmr4 | yeast | real, other pairs | 1 | 300 to 499 | 168 | 128 | 125 | 136 | 137 | 0.81 | 0.79 | 0.86 | 0.87 | no, yes, yes |
| gbmr4 | yeast | real, other pairs | 1 | 500 and more | 65 | 35 | 38 | 40 | 45 | 0.58 | 0.63 | 0.67 | 0.75 | yes, yes, yes |
| gbmr4 | yeast | real, other pairs | 0.1 | pooled | 551 | 50 | 48 | 45 | 48 | 0.96 | 0.92 | 0.86 | 0.92 | no, no, no |
| gbmr4 | yeast | real, other pairs | 0.1 | under 150 | 119 | 3 | 2 | 1 | 1 | 0.26 | 0.17 | 0.09 | 0.09 | no, no, no |
| gbmr4 | yeast | real, other pairs | 0.1 | 150 to 299 | 199 | 15 | 14 | 16 | 18 | 0.79 | 0.74 | 0.84 | 0.95 | no, yes, yes |
| gbmr4 | yeast | real, other pairs | 0.1 | 300 to 499 | 168 | 29 | 29 | 24 | 24 | 1.84 | 1.84 | 1.52 | 1.52 | same, yes, yes |
| gbmr4 | yeast | real, other pairs | 0.1 | 500 and more | 65 | 3 | 3 | 4 | 5 | 0.50 | 0.50 | 0.67 | 0.83 | same, yes, yes |
| hp | ecoli | random | 10 | pooled | 551 | 4838 | 4821 | 4857 | 4873 | 0.88 | 0.88 | 0.88 | 0.88 | no, yes, yes |
| hp | ecoli | random | 10 | under 150 | 119 | 623 | 648 | 655 | 627 | 0.52 | 0.54 | 0.55 | 0.53 | yes, yes, yes |
| hp | ecoli | random | 10 | 150 to 299 | 199 | 1825 | 1812 | 1820 | 1835 | 0.92 | 0.91 | 0.91 | 0.92 | no, no, yes |
| hp | ecoli | random | 10 | 300 to 499 | 168 | 1649 | 1637 | 1660 | 1677 | 0.98 | 0.97 | 0.99 | 1.00 | no, yes, yes |
| hp | ecoli | random | 10 | 500 and more | 65 | 741 | 724 | 722 | 734 | 1.14 | 1.11 | 1.11 | 1.13 | yes, yes, yes |
| hp | ecoli | random | 1 | pooled | 551 | 477 | 484 | 497 | 480 | 0.87 | 0.88 | 0.90 | 0.87 | yes, yes, yes |
| hp | ecoli | random | 1 | under 150 | 119 | 56 | 56 | 68 | 61 | 0.47 | 0.47 | 0.57 | 0.51 | same, yes, yes |
| hp | ecoli | random | 1 | 150 to 299 | 199 | 182 | 184 | 187 | 180 | 0.91 | 0.92 | 0.94 | 0.90 | yes, yes, no |
| hp | ecoli | random | 1 | 300 to 499 | 168 | 167 | 168 | 169 | 165 | 0.99 | 1.00 | 1.01 | 0.98 | yes, same, no |
| hp | ecoli | random | 1 | 500 and more | 65 | 72 | 76 | 73 | 74 | 1.11 | 1.17 | 1.12 | 1.14 | no, no, no |
| hp | ecoli | random | 0.1 | pooled | 551 | 56 | 57 | 56 | 54 | 1.02 | 1.03 | 1.02 | 0.98 | no, same, no |
| hp | ecoli | random | 0.1 | under 150 | 119 | 4 | 6 | 7 | 5 | 0.34 | 0.50 | 0.59 | 0.42 | yes, yes, yes |
| hp | ecoli | random | 0.1 | 150 to 299 | 199 | 21 | 21 | 21 | 21 | 1.06 | 1.06 | 1.06 | 1.06 | same, same, same |
| hp | ecoli | random | 0.1 | 300 to 499 | 168 | 24 | 23 | 23 | 23 | 1.43 | 1.37 | 1.37 | 1.37 | yes, yes, yes |
| hp | ecoli | random | 0.1 | 500 and more | 65 | 7 | 7 | 5 | 5 | 1.08 | 1.08 | 0.77 | 0.77 | same, no, no |
| hp | ecoli | shuffled, own species | 10 | pooled | 551 | 4363 | 4609 | 4556 | 4468 | 0.79 | 0.84 | 0.83 | 0.81 | yes, yes, yes |
| hp | ecoli | shuffled, own species | 10 | under 150 | 119 | 549 | 602 | 651 | 601 | 0.46 | 0.51 | 0.55 | 0.51 | yes, yes, yes |
| hp | ecoli | shuffled, own species | 10 | 150 to 299 | 199 | 1731 | 1719 | 1745 | 1758 | 0.87 | 0.86 | 0.88 | 0.88 | no, yes, yes |
| hp | ecoli | shuffled, own species | 10 | 300 to 499 | 168 | 1467 | 1638 | 1555 | 1488 | 0.87 | 0.97 | 0.93 | 0.89 | yes, yes, yes |
| hp | ecoli | shuffled, own species | 10 | 500 and more | 65 | 616 | 650 | 605 | 621 | 0.95 | 1.00 | 0.93 | 0.96 | yes, no, yes |
| hp | ecoli | shuffled, own species | 1 | pooled | 551 | 413 | 460 | 380 | 381 | 0.75 | 0.83 | 0.69 | 0.69 | yes, no, no |
| hp | ecoli | shuffled, own species | 1 | under 150 | 119 | 37 | 41 | 35 | 34 | 0.31 | 0.34 | 0.29 | 0.29 | yes, no, no |
| hp | ecoli | shuffled, own species | 1 | 150 to 299 | 199 | 172 | 186 | 156 | 158 | 0.86 | 0.93 | 0.78 | 0.79 | yes, no, no |
| hp | ecoli | shuffled, own species | 1 | 300 to 499 | 168 | 139 | 168 | 133 | 126 | 0.83 | 1.00 | 0.79 | 0.75 | yes, no, no |
| hp | ecoli | shuffled, own species | 1 | 500 and more | 65 | 65 | 65 | 56 | 63 | 1.00 | 1.00 | 0.86 | 0.97 | same, no, no |
| hp | ecoli | shuffled, own species | 0.1 | pooled | 551 | 32 | 45 | 29 | 27 | 0.58 | 0.82 | 0.53 | 0.49 | yes, no, no |
| hp | ecoli | shuffled, own species | 0.1 | under 150 | 119 | 1 | 1 | 1 | 1 | 0.08 | 0.08 | 0.08 | 0.08 | same, same, same |
| hp | ecoli | shuffled, own species | 0.1 | 150 to 299 | 199 | 15 | 20 | 9 | 11 | 0.75 | 1.00 | 0.45 | 0.55 | yes, no, no |
| hp | ecoli | shuffled, own species | 0.1 | 300 to 499 | 168 | 10 | 15 | 12 | 9 | 0.60 | 0.89 | 0.71 | 0.54 | yes, yes, no |
| hp | ecoli | shuffled, own species | 0.1 | 500 and more | 65 | 6 | 9 | 7 | 6 | 0.92 | 1.38 | 1.08 | 0.92 | no, same, same |
| hp | ecoli | shuffled | 10 | pooled | 759 | 5251 | 6560 | 6462 | 5444 | 0.69 | 0.86 | 0.85 | 0.72 | yes, yes, yes |
| hp | ecoli | shuffled | 10 | under 150 | 119 | 542 | 624 | 642 | 565 | 0.46 | 0.52 | 0.54 | 0.47 | yes, yes, yes |
| hp | ecoli | shuffled | 10 | 150 to 299 | 152 | 964 | 1191 | 1228 | 1007 | 0.63 | 0.78 | 0.81 | 0.66 | yes, yes, yes |
| hp | ecoli | shuffled | 10 | 300 to 499 | 195 | 1480 | 1752 | 1746 | 1544 | 0.76 | 0.90 | 0.90 | 0.79 | yes, yes, yes |
| hp | ecoli | shuffled | 10 | 500 and more | 293 | 2265 | 2993 | 2846 | 2328 | 0.77 | 1.02 | 0.97 | 0.79 | yes, yes, yes |
| hp | ecoli | shuffled | 1 | pooled | 759 | 429 | 609 | 521 | 412 | 0.57 | 0.80 | 0.69 | 0.54 | yes, yes, no |
| hp | ecoli | shuffled | 1 | under 150 | 119 | 37 | 44 | 38 | 35 | 0.31 | 0.37 | 0.32 | 0.29 | yes, yes, no |
| hp | ecoli | shuffled | 1 | 150 to 299 | 152 | 78 | 105 | 95 | 80 | 0.51 | 0.69 | 0.62 | 0.53 | yes, yes, yes |
| hp | ecoli | shuffled | 1 | 300 to 499 | 195 | 126 | 175 | 140 | 113 | 0.65 | 0.90 | 0.72 | 0.58 | yes, yes, no |
| hp | ecoli | shuffled | 1 | 500 and more | 293 | 188 | 285 | 248 | 184 | 0.64 | 0.97 | 0.85 | 0.63 | yes, yes, no |
| hp | ecoli | shuffled | 0.1 | pooled | 759 | 35 | 55 | 36 | 31 | 0.46 | 0.72 | 0.47 | 0.41 | yes, yes, no |
| hp | ecoli | shuffled | 0.1 | under 150 | 119 | 4 | 4 | 4 | 3 | 0.34 | 0.34 | 0.34 | 0.25 | same, same, no |
| hp | ecoli | shuffled | 0.1 | 150 to 299 | 152 | 4 | 9 | 6 | 3 | 0.26 | 0.59 | 0.39 | 0.20 | yes, yes, no |
| hp | ecoli | shuffled | 0.1 | 300 to 499 | 195 | 11 | 16 | 9 | 9 | 0.56 | 0.82 | 0.46 | 0.46 | yes, no, no |
| hp | ecoli | shuffled | 0.1 | 500 and more | 293 | 16 | 26 | 17 | 16 | 0.55 | 0.89 | 0.58 | 0.55 | yes, yes, same |
| hp | ecoli | reversed real | 10 | pooled | 759 | 5761 | 7482 | 6818 | 5647 | 0.76 | 0.99 | 0.90 | 0.74 | yes, yes, no |
| hp | ecoli | reversed real | 10 | under 150 | 119 | 528 | 640 | 625 | 522 | 0.44 | 0.54 | 0.53 | 0.44 | yes, yes, no |
| hp | ecoli | reversed real | 10 | 150 to 299 | 152 | 1092 | 1308 | 1197 | 1019 | 0.72 | 0.86 | 0.79 | 0.67 | yes, yes, no |
| hp | ecoli | reversed real | 10 | 300 to 499 | 195 | 1673 | 2024 | 1934 | 1675 | 0.86 | 1.04 | 0.99 | 0.86 | yes, yes, yes |
| hp | ecoli | reversed real | 10 | 500 and more | 293 | 2468 | 3510 | 3062 | 2431 | 0.84 | 1.20 | 1.05 | 0.83 | no, yes, no |
| hp | ecoli | reversed real | 1 | pooled | 759 | 520 | 754 | 575 | 473 | 0.69 | 0.99 | 0.76 | 0.62 | yes, yes, no |
| hp | ecoli | reversed real | 1 | under 150 | 119 | 37 | 55 | 42 | 29 | 0.31 | 0.46 | 0.35 | 0.24 | yes, yes, no |
| hp | ecoli | reversed real | 1 | 150 to 299 | 152 | 103 | 140 | 104 | 90 | 0.68 | 0.92 | 0.68 | 0.59 | yes, yes, no |
| hp | ecoli | reversed real | 1 | 300 to 499 | 195 | 151 | 202 | 164 | 141 | 0.77 | 1.04 | 0.84 | 0.72 | yes, yes, no |
| hp | ecoli | reversed real | 1 | 500 and more | 293 | 229 | 357 | 265 | 213 | 0.78 | 1.22 | 0.90 | 0.73 | yes, yes, no |
| hp | ecoli | reversed real | 0.1 | pooled | 759 | 46 | 75 | 47 | 40 | 0.61 | 0.99 | 0.62 | 0.53 | yes, yes, no |
| hp | ecoli | reversed real | 0.1 | under 150 | 119 | 5 | 6 | 2 | 2 | 0.42 | 0.50 | 0.17 | 0.17 | yes, no, no |
| hp | ecoli | reversed real | 0.1 | 150 to 299 | 152 | 7 | 14 | 6 | 7 | 0.46 | 0.92 | 0.39 | 0.46 | yes, no, same |
| hp | ecoli | reversed real | 0.1 | 300 to 499 | 195 | 15 | 19 | 14 | 14 | 0.77 | 0.97 | 0.72 | 0.72 | yes, no, no |
| hp | ecoli | reversed real | 0.1 | 500 and more | 293 | 19 | 36 | 25 | 17 | 0.65 | 1.23 | 0.85 | 0.58 | yes, yes, no |
| hp | ecoli | real, membrane pairs | 10 | pooled | 759 | 346 | 660 | 467 | 275 | 1.10 | 2.10 | 1.49 | 0.88 | no, no, no |
| hp | ecoli | real, membrane pairs | 10 | under 150 | 119 | 30 | 56 | 38 | 31 | 0.47 | 0.88 | 0.60 | 0.49 | yes, yes, yes |
| hp | ecoli | real, membrane pairs | 10 | 150 to 299 | 152 | 73 | 130 | 85 | 53 | 1.16 | 2.06 | 1.35 | 0.84 | no, no, no |
| hp | ecoli | real, membrane pairs | 10 | 300 to 499 | 195 | 97 | 147 | 118 | 78 | 1.28 | 1.93 | 1.55 | 1.03 | no, no, yes |
| hp | ecoli | real, membrane pairs | 10 | 500 and more | 293 | 146 | 327 | 226 | 113 | 1.31 | 2.94 | 2.03 | 1.01 | no, no, yes |
| hp | ecoli | real, membrane pairs | 1 | pooled | 759 | 40 | 90 | 51 | 32 | 1.27 | 2.87 | 1.62 | 1.02 | no, no, yes |
| hp | ecoli | real, membrane pairs | 1 | under 150 | 119 | 2 | 2 | 2 | 2 | 0.32 | 0.32 | 0.32 | 0.32 | same, same, same |
| hp | ecoli | real, membrane pairs | 1 | 150 to 299 | 152 | 6 | 10 | 4 | 4 | 0.95 | 1.58 | 0.63 | 0.63 | no, no, no |
| hp | ecoli | real, membrane pairs | 1 | 300 to 499 | 195 | 19 | 26 | 18 | 16 | 2.50 | 3.42 | 2.37 | 2.10 | no, yes, yes |
| hp | ecoli | real, membrane pairs | 1 | 500 and more | 293 | 13 | 52 | 27 | 10 | 1.17 | 4.67 | 2.42 | 0.90 | no, no, yes |
| hp | ecoli | real, membrane pairs | 0.1 | pooled | 759 | 4 | 11 | 6 | 4 | 1.27 | 3.50 | 1.91 | 1.27 | no, no, same |
| hp | ecoli | real, membrane pairs | 0.1 | under 150 | 119 | 1 | 1 | 1 | 1 | 1.58 | 1.58 | 1.58 | 1.58 | same, same, same |
| hp | ecoli | real, membrane pairs | 0.1 | 150 to 299 | 152 | 0 | 0 | 0 | 0 | 0.00 | 0.00 | 0.00 | 0.00 | same, same, same |
| hp | ecoli | real, membrane pairs | 0.1 | 300 to 499 | 195 | 2 | 3 | 3 | 2 | 2.63 | 3.95 | 3.95 | 2.63 | no, no, same |
| hp | ecoli | real, membrane pairs | 0.1 | 500 and more | 293 | 1 | 7 | 2 | 1 | 0.90 | 6.28 | 1.80 | 0.90 | no, no, same |
| hp | ecoli | real, other pairs | 10 | pooled | 759 | 5226 | 6676 | 6248 | 5262 | 0.72 | 0.92 | 0.86 | 0.73 | yes, yes, yes |
| hp | ecoli | real, other pairs | 10 | under 150 | 119 | 490 | 563 | 532 | 496 | 0.44 | 0.50 | 0.47 | 0.44 | yes, yes, yes |
| hp | ecoli | real, other pairs | 10 | 150 to 299 | 152 | 1033 | 1237 | 1182 | 1026 | 0.71 | 0.85 | 0.82 | 0.71 | yes, yes, no |
| hp | ecoli | real, other pairs | 10 | 300 to 499 | 195 | 1450 | 1797 | 1763 | 1540 | 0.78 | 0.96 | 0.95 | 0.83 | yes, yes, yes |
| hp | ecoli | real, other pairs | 10 | 500 and more | 293 | 2253 | 3079 | 2771 | 2200 | 0.81 | 1.10 | 0.99 | 0.79 | yes, yes, no |
| hp | ecoli | real, other pairs | 1 | pooled | 759 | 474 | 652 | 500 | 426 | 0.66 | 0.90 | 0.69 | 0.59 | yes, yes, no |
| hp | ecoli | real, other pairs | 1 | under 150 | 119 | 46 | 60 | 48 | 42 | 0.41 | 0.53 | 0.43 | 0.37 | yes, yes, no |
| hp | ecoli | real, other pairs | 1 | 150 to 299 | 152 | 108 | 124 | 101 | 96 | 0.74 | 0.86 | 0.70 | 0.66 | yes, no, no |
| hp | ecoli | real, other pairs | 1 | 300 to 499 | 195 | 112 | 150 | 123 | 110 | 0.60 | 0.81 | 0.66 | 0.59 | yes, yes, no |
| hp | ecoli | real, other pairs | 1 | 500 and more | 293 | 208 | 318 | 228 | 178 | 0.74 | 1.14 | 0.82 | 0.64 | yes, yes, no |
| hp | ecoli | real, other pairs | 0.1 | pooled | 759 | 33 | 60 | 35 | 24 | 0.46 | 0.83 | 0.48 | 0.33 | yes, yes, no |
| hp | ecoli | real, other pairs | 0.1 | under 150 | 119 | 2 | 4 | 3 | 2 | 0.18 | 0.36 | 0.27 | 0.18 | yes, yes, same |
| hp | ecoli | real, other pairs | 0.1 | 150 to 299 | 152 | 7 | 14 | 10 | 5 | 0.48 | 0.97 | 0.69 | 0.34 | yes, yes, no |
| hp | ecoli | real, other pairs | 0.1 | 300 to 499 | 195 | 8 | 15 | 11 | 8 | 0.43 | 0.81 | 0.59 | 0.43 | yes, yes, same |
| hp | ecoli | real, other pairs | 0.1 | 500 and more | 293 | 16 | 27 | 11 | 9 | 0.57 | 0.97 | 0.39 | 0.32 | yes, no, no |
| hp | yeast | random | 10 | pooled | 551 | 3777 | 4992 | 4902 | 3732 | 0.69 | 0.91 | 0.89 | 0.68 | yes, yes, no |
| hp | yeast | random | 10 | under 150 | 119 | 470 | 650 | 638 | 475 | 0.40 | 0.55 | 0.54 | 0.40 | yes, yes, yes |
| hp | yeast | random | 10 | 150 to 299 | 199 | 1441 | 1867 | 1833 | 1403 | 0.72 | 0.94 | 0.92 | 0.70 | yes, yes, no |
| hp | yeast | random | 10 | 300 to 499 | 168 | 1319 | 1753 | 1721 | 1304 | 0.79 | 1.04 | 1.02 | 0.78 | yes, yes, no |
| hp | yeast | random | 10 | 500 and more | 65 | 547 | 722 | 710 | 550 | 0.84 | 1.11 | 1.09 | 0.85 | yes, yes, yes |
| hp | yeast | random | 1 | pooled | 551 | 289 | 436 | 452 | 308 | 0.52 | 0.79 | 0.82 | 0.56 | yes, yes, yes |
| hp | yeast | random | 1 | under 150 | 119 | 32 | 48 | 51 | 33 | 0.27 | 0.40 | 0.43 | 0.28 | yes, yes, yes |
| hp | yeast | random | 1 | 150 to 299 | 199 | 119 | 170 | 171 | 118 | 0.60 | 0.85 | 0.86 | 0.59 | yes, yes, no |
| hp | yeast | random | 1 | 300 to 499 | 168 | 93 | 153 | 158 | 104 | 0.55 | 0.91 | 0.94 | 0.62 | yes, yes, yes |
| hp | yeast | random | 1 | 500 and more | 65 | 45 | 65 | 72 | 53 | 0.69 | 1.00 | 1.11 | 0.82 | yes, yes, yes |
| hp | yeast | random | 0.1 | pooled | 551 | 24 | 34 | 33 | 25 | 0.44 | 0.62 | 0.60 | 0.45 | yes, yes, yes |
| hp | yeast | random | 0.1 | under 150 | 119 | 0 | 2 | 2 | 1 | 0.00 | 0.17 | 0.17 | 0.08 | yes, yes, yes |
| hp | yeast | random | 0.1 | 150 to 299 | 199 | 9 | 12 | 12 | 9 | 0.45 | 0.60 | 0.60 | 0.45 | yes, yes, same |
| hp | yeast | random | 0.1 | 300 to 499 | 168 | 9 | 14 | 13 | 9 | 0.54 | 0.83 | 0.77 | 0.54 | yes, yes, same |
| hp | yeast | random | 0.1 | 500 and more | 65 | 6 | 6 | 6 | 6 | 0.92 | 0.92 | 0.92 | 0.92 | same, same, same |
| hp | yeast | shuffled | 10 | pooled | 551 | 3462 | 4610 | 5069 | 3949 | 0.63 | 0.84 | 0.92 | 0.72 | yes, yes, yes |
| hp | yeast | shuffled | 10 | under 150 | 119 | 520 | 655 | 734 | 576 | 0.44 | 0.55 | 0.62 | 0.48 | yes, yes, yes |
| hp | yeast | shuffled | 10 | 150 to 299 | 199 | 1355 | 1603 | 1772 | 1538 | 0.68 | 0.81 | 0.89 | 0.77 | yes, yes, yes |
| hp | yeast | shuffled | 10 | 300 to 499 | 168 | 1129 | 1785 | 1920 | 1280 | 0.67 | 1.06 | 1.14 | 0.76 | yes, yes, yes |
| hp | yeast | shuffled | 10 | 500 and more | 65 | 458 | 567 | 643 | 555 | 0.70 | 0.87 | 0.99 | 0.85 | yes, yes, yes |
| hp | yeast | shuffled | 1 | pooled | 551 | 265 | 363 | 395 | 294 | 0.48 | 0.66 | 0.72 | 0.53 | yes, yes, yes |
| hp | yeast | shuffled | 1 | under 150 | 119 | 43 | 59 | 64 | 51 | 0.36 | 0.50 | 0.54 | 0.43 | yes, yes, yes |
| hp | yeast | shuffled | 1 | 150 to 299 | 199 | 85 | 107 | 125 | 94 | 0.43 | 0.54 | 0.63 | 0.47 | yes, yes, yes |
| hp | yeast | shuffled | 1 | 300 to 499 | 168 | 110 | 156 | 159 | 112 | 0.65 | 0.93 | 0.95 | 0.67 | yes, yes, yes |
| hp | yeast | shuffled | 1 | 500 and more | 65 | 27 | 41 | 47 | 37 | 0.42 | 0.63 | 0.72 | 0.57 | yes, yes, yes |
| hp | yeast | shuffled | 0.1 | pooled | 551 | 35 | 47 | 50 | 36 | 0.64 | 0.85 | 0.91 | 0.65 | yes, yes, yes |
| hp | yeast | shuffled | 0.1 | under 150 | 119 | 17 | 18 | 18 | 18 | 1.43 | 1.51 | 1.51 | 1.51 | no, no, no |
| hp | yeast | shuffled | 0.1 | 150 to 299 | 199 | 7 | 13 | 12 | 7 | 0.35 | 0.65 | 0.60 | 0.35 | yes, yes, same |
| hp | yeast | shuffled | 0.1 | 300 to 499 | 168 | 7 | 12 | 15 | 7 | 0.42 | 0.71 | 0.89 | 0.42 | yes, yes, same |
| hp | yeast | shuffled | 0.1 | 500 and more | 65 | 4 | 4 | 5 | 4 | 0.62 | 0.62 | 0.77 | 0.62 | same, yes, same |
| hp | yeast | reversed real | 10 | pooled | 551 | 3691 | 4929 | 5332 | 4226 | 0.67 | 0.89 | 0.97 | 0.77 | yes, yes, yes |
| hp | yeast | reversed real | 10 | under 150 | 119 | 551 | 705 | 706 | 593 | 0.46 | 0.59 | 0.59 | 0.50 | yes, yes, yes |
| hp | yeast | reversed real | 10 | 150 to 299 | 199 | 1447 | 1757 | 1898 | 1624 | 0.73 | 0.88 | 0.95 | 0.82 | yes, yes, yes |
| hp | yeast | reversed real | 10 | 300 to 499 | 168 | 1185 | 1749 | 1873 | 1338 | 0.71 | 1.04 | 1.11 | 0.80 | yes, yes, yes |
| hp | yeast | reversed real | 10 | 500 and more | 65 | 508 | 718 | 855 | 671 | 0.78 | 1.10 | 1.32 | 1.03 | yes, no, yes |
| hp | yeast | reversed real | 1 | pooled | 551 | 300 | 437 | 473 | 338 | 0.54 | 0.79 | 0.86 | 0.61 | yes, yes, yes |
| hp | yeast | reversed real | 1 | under 150 | 119 | 26 | 47 | 49 | 36 | 0.22 | 0.40 | 0.41 | 0.30 | yes, yes, yes |
| hp | yeast | reversed real | 1 | 150 to 299 | 199 | 124 | 152 | 173 | 128 | 0.62 | 0.76 | 0.87 | 0.64 | yes, yes, yes |
| hp | yeast | reversed real | 1 | 300 to 499 | 168 | 105 | 178 | 186 | 126 | 0.62 | 1.06 | 1.11 | 0.75 | yes, yes, yes |
| hp | yeast | reversed real | 1 | 500 and more | 65 | 45 | 60 | 65 | 48 | 0.69 | 0.92 | 1.00 | 0.74 | yes, yes, yes |
| hp | yeast | reversed real | 0.1 | pooled | 551 | 23 | 39 | 40 | 26 | 0.42 | 0.71 | 0.73 | 0.47 | yes, yes, yes |
| hp | yeast | reversed real | 0.1 | under 150 | 119 | 2 | 6 | 5 | 2 | 0.17 | 0.50 | 0.42 | 0.17 | yes, yes, same |
| hp | yeast | reversed real | 0.1 | 150 to 299 | 199 | 9 | 13 | 14 | 14 | 0.45 | 0.65 | 0.70 | 0.70 | yes, yes, yes |
| hp | yeast | reversed real | 0.1 | 300 to 499 | 168 | 8 | 14 | 15 | 6 | 0.48 | 0.83 | 0.89 | 0.36 | yes, yes, no |
| hp | yeast | reversed real | 0.1 | 500 and more | 65 | 4 | 6 | 6 | 4 | 0.62 | 0.92 | 0.92 | 0.62 | yes, yes, same |
| hp | yeast | real, membrane pairs | 10 | pooled | 551 | 217 | 508 | 393 | 187 | 0.85 | 1.99 | 1.54 | 0.73 | no, no, no |
| hp | yeast | real, membrane pairs | 10 | under 150 | 119 | 31 | 77 | 53 | 24 | 0.70 | 1.73 | 1.19 | 0.54 | no, yes, no |
| hp | yeast | real, membrane pairs | 10 | 150 to 299 | 199 | 69 | 127 | 106 | 64 | 0.90 | 1.65 | 1.38 | 0.83 | no, no, no |
| hp | yeast | real, membrane pairs | 10 | 300 to 499 | 168 | 75 | 235 | 179 | 62 | 0.84 | 2.62 | 2.00 | 0.69 | no, no, no |
| hp | yeast | real, membrane pairs | 10 | 500 and more | 65 | 42 | 69 | 55 | 37 | 0.94 | 1.55 | 1.24 | 0.83 | no, no, no |
| hp | yeast | real, membrane pairs | 1 | pooled | 551 | 17 | 43 | 36 | 16 | 0.67 | 1.68 | 1.41 | 0.63 | no, no, no |
| hp | yeast | real, membrane pairs | 1 | under 150 | 119 | 3 | 11 | 7 | 3 | 0.67 | 2.47 | 1.57 | 0.67 | no, no, same |
| hp | yeast | real, membrane pairs | 1 | 150 to 299 | 199 | 2 | 4 | 5 | 3 | 0.26 | 0.52 | 0.65 | 0.39 | yes, yes, yes |
| hp | yeast | real, membrane pairs | 1 | 300 to 499 | 168 | 9 | 22 | 19 | 7 | 1.00 | 2.46 | 2.12 | 0.78 | no, no, no |
| hp | yeast | real, membrane pairs | 1 | 500 and more | 65 | 3 | 6 | 5 | 3 | 0.68 | 1.35 | 1.12 | 0.68 | no, yes, same |
| hp | yeast | real, membrane pairs | 0.1 | pooled | 551 | 2 | 3 | 3 | 2 | 0.78 | 1.17 | 1.17 | 0.78 | yes, yes, same |
| hp | yeast | real, membrane pairs | 0.1 | under 150 | 119 | 0 | 1 | 0 | 0 | 0.00 | 2.24 | 0.00 | 0.00 | no, same, same |
| hp | yeast | real, membrane pairs | 0.1 | 150 to 299 | 199 | 1 | 1 | 1 | 1 | 1.30 | 1.30 | 1.30 | 1.30 | same, same, same |
| hp | yeast | real, membrane pairs | 0.1 | 300 to 499 | 168 | 0 | 1 | 1 | 0 | 0.00 | 1.12 | 1.12 | 0.00 | yes, yes, same |
| hp | yeast | real, membrane pairs | 0.1 | 500 and more | 65 | 1 | 0 | 1 | 1 | 2.25 | 0.00 | 2.25 | 2.25 | yes, same, same |
| hp | yeast | real, other pairs | 10 | pooled | 551 | 3379 | 4270 | 4682 | 3878 | 0.65 | 0.82 | 0.90 | 0.74 | yes, yes, yes |
| hp | yeast | real, other pairs | 10 | under 150 | 119 | 456 | 561 | 596 | 500 | 0.40 | 0.49 | 0.52 | 0.44 | yes, yes, yes |
| hp | yeast | real, other pairs | 10 | 150 to 299 | 199 | 1396 | 1655 | 1805 | 1605 | 0.73 | 0.87 | 0.95 | 0.84 | yes, yes, yes |
| hp | yeast | real, other pairs | 10 | 300 to 499 | 168 | 1054 | 1480 | 1651 | 1227 | 0.67 | 0.94 | 1.05 | 0.78 | yes, yes, yes |
| hp | yeast | real, other pairs | 10 | 500 and more | 65 | 473 | 574 | 630 | 546 | 0.79 | 0.96 | 1.05 | 0.91 | yes, yes, yes |
| hp | yeast | real, other pairs | 1 | pooled | 551 | 263 | 369 | 415 | 306 | 0.50 | 0.71 | 0.80 | 0.59 | yes, yes, yes |
| hp | yeast | real, other pairs | 1 | under 150 | 119 | 37 | 57 | 56 | 42 | 0.32 | 0.50 | 0.49 | 0.37 | yes, yes, yes |
| hp | yeast | real, other pairs | 1 | 150 to 299 | 199 | 91 | 125 | 150 | 115 | 0.48 | 0.66 | 0.79 | 0.61 | yes, yes, yes |
| hp | yeast | real, other pairs | 1 | 300 to 499 | 168 | 89 | 130 | 143 | 94 | 0.56 | 0.83 | 0.91 | 0.60 | yes, yes, yes |
| hp | yeast | real, other pairs | 1 | 500 and more | 65 | 46 | 57 | 66 | 55 | 0.77 | 0.95 | 1.10 | 0.92 | yes, yes, yes |
| hp | yeast | real, other pairs | 0.1 | pooled | 551 | 28 | 42 | 43 | 27 | 0.54 | 0.80 | 0.82 | 0.52 | yes, yes, no |
| hp | yeast | real, other pairs | 0.1 | under 150 | 119 | 5 | 5 | 7 | 5 | 0.44 | 0.44 | 0.61 | 0.44 | same, yes, same |
| hp | yeast | real, other pairs | 0.1 | 150 to 299 | 199 | 9 | 16 | 16 | 10 | 0.47 | 0.84 | 0.84 | 0.53 | yes, yes, yes |
| hp | yeast | real, other pairs | 0.1 | 300 to 499 | 168 | 11 | 17 | 15 | 8 | 0.70 | 1.08 | 0.95 | 0.51 | yes, yes, no |
| hp | yeast | real, other pairs | 0.1 | 500 and more | 65 | 3 | 4 | 5 | 4 | 0.50 | 0.67 | 0.83 | 0.67 | yes, yes, yes |

B: 251 of 330 rows moved closer to 1; the highest reading after is 6.28 (hp, ecoli, real, membrane pairs, E ≤ 0.1, 500 and more).
C: 255 of 330 rows moved closer to 1; the highest reading after is 3.95 (gbmr4, ecoli, real, membrane pairs, E ≤ 0.1, 300 to 499; hp, ecoli, real, membrane pairs, E ≤ 0.1, 300 to 499).
D: 154 of 330 rows moved closer to 1; the highest reading after is 2.63 (gbmr4, ecoli, real, membrane pairs, E ≤ 0.1, 300 to 499; hp, ecoli, real, membrane pairs, E ≤ 0.1, 300 to 499).
