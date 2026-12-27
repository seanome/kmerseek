# Does masking low-complexity segments let `region-scaled` pass?

No. No option passes for gbmr4 or for HP, the two-letter hydrophobic/polar alphabet
hp_lehninger2, and no default changes. The two failures mean different things:

- **HP: not luck.** With the mask, two membrane proteins with no shared annotation still get
  E-values that are too low: 1.49 (E. coli) and 1.54 (yeast) times the pairs expected at E ≤ 10,
  where the limit is 1.25. Of its 165 rows, 22 are above the limit, and 12 of those have less than a
  1 in 100 chance if the E-values were right.
- **gbmr4: could be luck.** With the mask, 10 of 165 rows are above the limit, all at E ≤ 0.1, and
  none has less than a 1 in 100 chance. About 13 rows would be above it by luck even if every
  E-value were right, so these 10 do not show that the E-values are wrong. The rule was written
  before the searches, and by that rule gbmr4 fails.

**What a reading is.** Here a reading is the pairs found over the pairs expected at E ≤ 10, 1 or
0.1. A search with E-values that are right finds as many chance pairs as they promise, and reads 1.
Above 1 the E-values are too low. An option passes when no group of queries reads above 1.25.
[PR 198](https://github.com/seanome/proteosaurus/pull/198) and
[PR 199](https://github.com/seanome/proteosaurus/pull/199) measure just above and just below E = 1
instead, so their counts above 1.25 cannot be compared with the counts here.

**What to measure again.** The readings are for `main` at 84cda78 (kmerseek 0.6.1), 26 December
2026, and must be measured again after the pull requests on the closed-form K, the search area and
the shared k-mer filter merge.

**K-mer sizes.** gbmr4 was measured at k = 10 and HP at k = 15. The sizes now in use run from the
first k with a possible k-mer missing from the human proteome to the first with one missing from
Swiss-Prot: 7 for gbmr4, and 19 to 23 for HP. The results here say nothing about those sizes.
[PR 198](https://github.com/seanome/proteosaurus/pull/198) measures them.

![Pairs found over pairs expected at E ≤ 10 and E ≤ 0.1](../images/mask_before_rule_ecoli_yeast.png)

At E ≤ 0.1 few pairs are expected, so the marks scatter widely: gbmr4's highest masked reading, 3.95,
is 3 pairs where 0.8 are expected. E ≤ 1 is not drawn. It is in the
[table of readings](mask_before_rule_readings.tsv).

| Option | Rule (`--pr-same-from`) | `--seg-mask` | Folder of the searches |
|---|---|---|---|
| default | `region-length-scaled` | off | A |
| region-scaled | `region-scaled` | off | B |
| region-scaled with mask | `region-scaled` | on | C |
| default with mask | `region-length-scaled` | on | D |

**Queries.** Every 8th protein of E. coli or yeast, as it is (real), reversed or shuffled, and random
proteins searched against random proteins. Real and reversed queries are always from the species that is
not the database. Membrane pairs: both proteins have a transmembrane feature in UniProt, and they
share no Pfam, InterPro, PANTHER, eggNOG or OrthoDB identifier. Other pairs: they share none either,
and at least one has no transmembrane feature.

## Verdict

The choice was made on E. coli and committed (0038b41) before the other three options were searched
on yeast. The shared default run had already searched yeast with the default.

| alphabet | option | rows | above 1.25 | above 1.25 by luck if all E-values were right | of those, chance < 0.01 | highest | mean distance from 1, pooled rows | passes |
|---|---|---|---|---|---|---|---|---|
| gbmr4 | default | 165 | 11 | 12.9 | 3 | 3.35 | 0.322 | no |
| gbmr4 | region-scaled | 165 | 13 | 12.9 | 4 | 5.58 | 0.307 | no |
| gbmr4 | region-scaled with mask | 165 | 10 | 12.9 | 0 | 3.95 | 0.270 | no |
| gbmr4 | default with mask | 165 | 9 | 12.9 | 0 | 2.63 | 0.336 | no |
| hp | default | 165 | 11 | 12.9 | 2 | 2.63 | 0.339 | no |
| hp | region-scaled | 165 | 26 | 12.9 | 17 | 6.28 | 0.355 | no |
| hp | region-scaled with mask | 165 | 22 | 12.9 | 12 | 3.95 | 0.275 | no |
| hp | default with mask | 165 | 8 | 12.9 | 1 | 2.63 | 0.335 | no |

**How much is luck.** Many rows expect fewer than 10 pairs, where 1.25 is within ordinary luck. If all
E-values were right, about 13 of the 165 rows would still read above 1.25, so an option with right
E-values would be expected to fail this rule too. (Poisson counts, pairs taken as independent. Pairs from one query are not,
so the chances in the tables are too small.) The column "chance < 0.01" tells the two cases apart.
For HP, luck does not explain `region-scaled` without the mask (17 such rows) or with it (12). For
gbmr4 with the mask there is none. The default has some for both alphabets: 43 pairs against 16.8 (gbmr4,
reversed E. coli on yeast, E ≤ 0.1, 300 to 499 residues) and 19 against 7.6 (HP membrane pairs on
E. coli, E ≤ 1, 300 to 499), so today's default is not clean either. In the first of those groups,
region-scaled with mask finds 22. Searching every protein, not every 8th, would show whether
region-scaled with mask is right for gbmr4.

**gbmr4 (k = 10): the default stays.** gbmr4 shows no membrane excess to repair at E ≤ 10
(`region-scaled` without the mask reads 0.86 on E. coli and 0.66 on yeast) or at E ≤ 1 (0.73 and
0.82). At E ≤ 0.1 there are too few pairs to say (6 and 5). With the mask, the clearest row above
1.25 has 13 pairs where 6.5 are expected.

**HP (k = 15): the default stays.** Membrane pairs, all queries together:

| Database | E ≤ | default | region-scaled | region-scaled with mask | default with mask |
|---|---|---|---|---|---|
| E. coli | 10 | 1.10 | 2.10 | 1.49 | 0.88 |
| E. coli | 1 | 1.27 | 2.87 | 1.62 | 1.02 |
| yeast | 10 | 0.85 | 1.99 | 1.54 | 0.73 |
| yeast | 1 | 0.67 | 1.68 | 1.41 | 0.63 |

The mask removes about half of the excess under `region-scaled`, not all of it. Reversed E. coli
proteins of 500 and more residues, searched against yeast, read 1.32 under `region-scaled` with the
mask (855 pairs, 650 expected) and 1.10 without it. The default with the mask lowers the membrane
pairs further, and still has 8 rows above 1.25.

*Length changes these numbers, not the verdict.* The table counts each target protein once. A long
protein collects more chance pairs, and E. coli membrane proteins are longer than its other
proteins: 21.9% of the proteins, 25.0% of the residues. In the random database, where a protein
keeps its length but has no membrane, their stand-ins take 26.2% (gbmr4) and 25.9% (HP) of the
pairs. In yeast they are 20.3% of the proteins and 19.0% of the residues, and take 20.3% (gbmr4) and
18.3% (HP). With targets counted by their residues, HP reads:

| Database | E ≤ | default | region-scaled | region-scaled with mask | default with mask |
|---|---|---|---|---|---|
| E. coli | 10 | 0.97 | 1.84 | 1.30 | 0.77 |
| E. coli | 1 | 1.12 | 2.51 | 1.42 | 0.89 |
| yeast | 10 | 0.91 | 2.12 | 1.64 | 0.78 |
| yeast | 1 | 0.71 | 1.80 | 1.50 | 0.67 |

`region-scaled` still fails, with and without the mask. The default's two readings above 1.25 at
E ≤ 10 (1.28 and 1.31, E. coli) become 1.12 and 1.15.

**Against the default, over all 330 rows** (165 per alphabet):

- Region-scaled: 251 of 330 rows moved closer to 1; the highest reading after is 6.28 (hp, ecoli, real yeast, membrane pairs, E ≤ 0.1, 500 and more).
- Region-scaled with mask: 255 of 330 rows moved closer to 1; the highest reading after is 3.95 (gbmr4, ecoli, real yeast, membrane pairs, E ≤ 0.1, 300 to 499; hp, ecoli, real yeast, membrane pairs, E ≤ 0.1, 300 to 499).
- Default with mask: 154 of 330 rows moved closer to 1; the highest reading after is 2.63 (gbmr4, ecoli, real yeast, membrane pairs, E ≤ 0.1, 300 to 499; hp, ecoli, real yeast, membrane pairs, E ≤ 0.1, 300 to 499).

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

| Alphabet | Related by | Pairs | default | region-scaled | region-scaled with mask | default with mask |
|---|---|---|---|---|---|---|
| gbmr4 | PANTHER family | 201 | 110 | 110 | 109 | 108 |
| gbmr4 | PANTHER subfamily | 73 | 49 | 49 | 49 | 48 |
| HP | PANTHER family | 201 | 72 | 73 | 70 | 72 |
| HP | PANTHER subfamily | 73 | 27 | 27 | 26 | 27 |

## Checks

- **Known-answer control: failed in some rows.** On random proteins a search with the mask should
  agree with the same search without it, within 5% in every row. Of 60 rows, 13 do not. All 13 are at E ≤ 1 or 0.1, most with few
  pairs. Where both
  searches found pairs, the largest gap is 0.29, 5 pairs against 7. One is a pooled row: 289 pairs under the default and 308
  with the mask (HP, yeast, E ≤ 1). The table is below. SEG is not idle on random proteins: it hides 2.4% of the
  residues of the random E. coli database. The HP fits count 10% (E. coli) and 8% (yeast) fewer
  regions with the mask.
- **Reproduction: passed.** `region-scaled` on HP membrane pairs, yeast on E. coli, reads 2.10 (E ≤ 10) and 2.87
  (E ≤ 1), 11% and 21% above the earlier 1.90 and 2.38 and inside the 25% allowed.
- The default, fitted during each search, gives the same 22 tables as the shared default run, fitted at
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
option, database, query kind, cutoff and group, 1,320 rows. `mask_tables.py options` sets the four
options side by side, 330 rows. The tables here and the figure come
from it (`mask_tables.py`, `mask_figure.py`). `membrane_and_related.py` counts the hidden
residues, the related pairs, and the membrane pairs expected by length. One yeast protein, P32897,
has a transmembrane feature with an unknown end (`1..?`): it counts as a membrane protein, but its
residues count as other residues.

## Every row above 1.25

| alphabet | option | database | query kind | E ≤ | group | pairs | expected | found over expected | chance of this many or more |
|---|---|---|---|---|---|---|---|---|---|
| gbmr4 | default | ecoli | random | 1 | 500 and more | 82 | 65.0 | 1.26 | 0.023 |
| gbmr4 | default | ecoli | random | 0.1 | pooled | 73 | 55.1 | 1.32 | 0.012 |
| gbmr4 | default | ecoli | random | 0.1 | 150 to 299 | 25 | 19.9 | 1.26 | 0.15 |
| gbmr4 | default | ecoli | random | 0.1 | 300 to 499 | 26 | 16.8 | 1.55 | 0.022 |
| gbmr4 | default | ecoli | random | 0.1 | 500 and more | 14 | 6.5 | 2.15 | 0.0071 |
| gbmr4 | default | ecoli | real yeast, membrane pairs | 0.1 | pooled | 4 | 3.1 | 1.27 | 0.38 |
| gbmr4 | default | ecoli | real yeast, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| gbmr4 | default | ecoli | real yeast, membrane pairs | 0.1 | 500 and more | 2 | 1.1 | 1.80 | 0.31 |
| gbmr4 | default | yeast | reversed E. coli | 0.1 | 300 to 499 | 43 | 16.8 | 2.56 | 6.6e-08 |
| gbmr4 | default | yeast | real E. coli, membrane pairs | 0.1 | 300 to 499 | 3 | 0.9 | 3.35 | 0.062 |
| gbmr4 | default | yeast | real E. coli, other pairs | 0.1 | 300 to 499 | 29 | 15.8 | 1.84 | 0.0018 |
| gbmr4 | region-scaled | ecoli | random | 0.1 | pooled | 73 | 55.1 | 1.32 | 0.012 |
| gbmr4 | region-scaled | ecoli | random | 0.1 | 150 to 299 | 25 | 19.9 | 1.26 | 0.15 |
| gbmr4 | region-scaled | ecoli | random | 0.1 | 300 to 499 | 26 | 16.8 | 1.55 | 0.022 |
| gbmr4 | region-scaled | ecoli | random | 0.1 | 500 and more | 14 | 6.5 | 2.15 | 0.0071 |
| gbmr4 | region-scaled | ecoli | real yeast, membrane pairs | 1 | under 150 | 8 | 6.3 | 1.26 | 0.3 |
| gbmr4 | region-scaled | ecoli | real yeast, membrane pairs | 0.1 | pooled | 6 | 3.1 | 1.91 | 0.099 |
| gbmr4 | region-scaled | ecoli | real yeast, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| gbmr4 | region-scaled | ecoli | real yeast, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| gbmr4 | region-scaled | ecoli | real yeast, membrane pairs | 0.1 | 500 and more | 3 | 1.1 | 2.69 | 0.1 |
| gbmr4 | region-scaled | yeast | reversed E. coli | 0.1 | 300 to 499 | 41 | 16.8 | 2.44 | 4.3e-07 |
| gbmr4 | region-scaled | yeast | real E. coli, membrane pairs | 0.1 | pooled | 5 | 2.6 | 1.96 | 0.12 |
| gbmr4 | region-scaled | yeast | real E. coli, membrane pairs | 0.1 | 300 to 499 | 5 | 0.9 | 5.58 | 0.0023 |
| gbmr4 | region-scaled | yeast | real E. coli, other pairs | 0.1 | 300 to 499 | 29 | 15.8 | 1.84 | 0.0018 |
| gbmr4 | region-scaled with mask | ecoli | random | 0.1 | pooled | 71 | 55.1 | 1.29 | 0.022 |
| gbmr4 | region-scaled with mask | ecoli | random | 0.1 | 300 to 499 | 25 | 16.8 | 1.49 | 0.036 |
| gbmr4 | region-scaled with mask | ecoli | random | 0.1 | 500 and more | 13 | 6.5 | 2.00 | 0.016 |
| gbmr4 | region-scaled with mask | ecoli | shuffled yeast | 0.1 | under 150 | 17 | 11.9 | 1.43 | 0.096 |
| gbmr4 | region-scaled with mask | ecoli | real yeast, membrane pairs | 0.1 | pooled | 7 | 3.1 | 2.23 | 0.041 |
| gbmr4 | region-scaled with mask | ecoli | real yeast, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| gbmr4 | region-scaled with mask | ecoli | real yeast, membrane pairs | 0.1 | 300 to 499 | 3 | 0.8 | 3.95 | 0.042 |
| gbmr4 | region-scaled with mask | ecoli | real yeast, membrane pairs | 0.1 | 500 and more | 3 | 1.1 | 2.69 | 0.1 |
| gbmr4 | region-scaled with mask | yeast | reversed E. coli | 0.1 | 300 to 499 | 22 | 16.8 | 1.31 | 0.13 |
| gbmr4 | region-scaled with mask | yeast | real E. coli, other pairs | 0.1 | 300 to 499 | 24 | 15.8 | 1.52 | 0.032 |
| gbmr4 | default with mask | ecoli | random | 0.1 | pooled | 71 | 55.1 | 1.29 | 0.022 |
| gbmr4 | default with mask | ecoli | random | 0.1 | 150 to 299 | 25 | 19.9 | 1.26 | 0.15 |
| gbmr4 | default with mask | ecoli | random | 0.1 | 300 to 499 | 25 | 16.8 | 1.49 | 0.036 |
| gbmr4 | default with mask | ecoli | random | 0.1 | 500 and more | 13 | 6.5 | 2.00 | 0.016 |
| gbmr4 | default with mask | ecoli | real yeast, membrane pairs | 0.1 | pooled | 4 | 3.1 | 1.27 | 0.38 |
| gbmr4 | default with mask | ecoli | real yeast, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| gbmr4 | default with mask | ecoli | real yeast, membrane pairs | 0.1 | 500 and more | 2 | 1.1 | 1.80 | 0.31 |
| gbmr4 | default with mask | yeast | reversed E. coli | 0.1 | 300 to 499 | 23 | 16.8 | 1.37 | 0.087 |
| gbmr4 | default with mask | yeast | real E. coli, other pairs | 0.1 | 300 to 499 | 24 | 15.8 | 1.52 | 0.032 |
| hp | default | ecoli | random | 0.1 | 300 to 499 | 24 | 16.8 | 1.43 | 0.057 |
| hp | default | ecoli | real yeast, membrane pairs | 10 | 300 to 499 | 97 | 76.0 | 1.28 | 0.012 |
| hp | default | ecoli | real yeast, membrane pairs | 10 | 500 and more | 146 | 111.4 | 1.31 | 0.00097 |
| hp | default | ecoli | real yeast, membrane pairs | 1 | pooled | 40 | 31.4 | 1.27 | 0.078 |
| hp | default | ecoli | real yeast, membrane pairs | 1 | 300 to 499 | 19 | 7.6 | 2.50 | 0.00036 |
| hp | default | ecoli | real yeast, membrane pairs | 0.1 | pooled | 4 | 3.1 | 1.27 | 0.38 |
| hp | default | ecoli | real yeast, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| hp | default | ecoli | real yeast, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| hp | default | yeast | shuffled E. coli | 0.1 | under 150 | 17 | 11.9 | 1.43 | 0.096 |
| hp | default | yeast | real E. coli, membrane pairs | 0.1 | 150 to 299 | 1 | 0.8 | 1.30 | 0.54 |
| hp | default | yeast | real E. coli, membrane pairs | 0.1 | 500 and more | 1 | 0.4 | 2.25 | 0.36 |
| hp | region-scaled | ecoli | random | 0.1 | 300 to 499 | 23 | 16.8 | 1.37 | 0.087 |
| hp | region-scaled | ecoli | shuffled E. coli | 0.1 | 500 and more | 9 | 6.5 | 1.38 | 0.21 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 10 | pooled | 660 | 313.9 | 2.10 | 6.1e-65 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 10 | 150 to 299 | 130 | 63.1 | 2.06 | 1.2e-13 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 10 | 300 to 499 | 147 | 76.0 | 1.93 | 3.6e-13 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 10 | 500 and more | 327 | 111.4 | 2.94 | 1.7e-61 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 1 | pooled | 90 | 31.4 | 2.87 | 1.2e-17 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 1 | 150 to 299 | 10 | 6.3 | 1.58 | 0.11 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 1 | 300 to 499 | 26 | 7.6 | 3.42 | 1.4e-07 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 1 | 500 and more | 52 | 11.1 | 4.67 | 6.3e-19 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 0.1 | pooled | 11 | 3.1 | 3.50 | 0.00043 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 0.1 | 300 to 499 | 3 | 0.8 | 3.95 | 0.042 |
| hp | region-scaled | ecoli | real yeast, membrane pairs | 0.1 | 500 and more | 7 | 1.1 | 6.28 | 0.00016 |
| hp | region-scaled | yeast | shuffled E. coli | 0.1 | under 150 | 18 | 11.9 | 1.51 | 0.059 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 10 | pooled | 508 | 255.5 | 1.99 | 3.9e-44 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 10 | under 150 | 77 | 44.6 | 1.73 | 6.5e-06 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 10 | 150 to 299 | 127 | 76.9 | 1.65 | 1.1e-07 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 10 | 300 to 499 | 235 | 89.6 | 2.62 | 2.3e-37 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 10 | 500 and more | 69 | 44.4 | 1.55 | 0.00039 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 1 | pooled | 43 | 25.6 | 1.68 | 0.001 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 1 | under 150 | 11 | 4.5 | 2.47 | 0.0062 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 1 | 300 to 499 | 22 | 9.0 | 2.46 | 0.00016 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 1 | 500 and more | 6 | 4.4 | 1.35 | 0.29 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 0.1 | under 150 | 1 | 0.4 | 2.24 | 0.36 |
| hp | region-scaled | yeast | real E. coli, membrane pairs | 0.1 | 150 to 299 | 1 | 0.8 | 1.30 | 0.54 |
| hp | region-scaled with mask | ecoli | random | 0.1 | 300 to 499 | 23 | 16.8 | 1.37 | 0.087 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 10 | pooled | 467 | 313.9 | 1.49 | 4.7e-16 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 10 | 150 to 299 | 85 | 63.1 | 1.35 | 0.005 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 10 | 300 to 499 | 118 | 76.0 | 1.55 | 5e-06 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 10 | 500 and more | 226 | 111.4 | 2.03 | 1.1e-21 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 1 | pooled | 51 | 31.4 | 1.62 | 0.0008 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 1 | 300 to 499 | 18 | 7.6 | 2.37 | 0.00092 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 1 | 500 and more | 27 | 11.1 | 2.42 | 4e-05 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 0.1 | pooled | 6 | 3.1 | 1.91 | 0.099 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 0.1 | 300 to 499 | 3 | 0.8 | 3.95 | 0.042 |
| hp | region-scaled with mask | ecoli | real yeast, membrane pairs | 0.1 | 500 and more | 2 | 1.1 | 1.80 | 0.31 |
| hp | region-scaled with mask | yeast | shuffled E. coli | 0.1 | under 150 | 18 | 11.9 | 1.51 | 0.059 |
| hp | region-scaled with mask | yeast | reversed E. coli | 10 | 500 and more | 855 | 650.0 | 1.32 | 9.7e-15 |
| hp | region-scaled with mask | yeast | real E. coli, membrane pairs | 10 | pooled | 393 | 255.5 | 1.54 | 9.6e-16 |
| hp | region-scaled with mask | yeast | real E. coli, membrane pairs | 10 | 150 to 299 | 106 | 76.9 | 1.38 | 0.00096 |
| hp | region-scaled with mask | yeast | real E. coli, membrane pairs | 10 | 300 to 499 | 179 | 89.6 | 2.00 | 6.3e-17 |
| hp | region-scaled with mask | yeast | real E. coli, membrane pairs | 1 | pooled | 36 | 25.6 | 1.41 | 0.029 |
| hp | region-scaled with mask | yeast | real E. coli, membrane pairs | 1 | under 150 | 7 | 4.5 | 1.57 | 0.16 |
| hp | region-scaled with mask | yeast | real E. coli, membrane pairs | 1 | 300 to 499 | 19 | 9.0 | 2.12 | 0.0023 |
| hp | region-scaled with mask | yeast | real E. coli, membrane pairs | 0.1 | 150 to 299 | 1 | 0.8 | 1.30 | 0.54 |
| hp | region-scaled with mask | yeast | real E. coli, membrane pairs | 0.1 | 500 and more | 1 | 0.4 | 2.25 | 0.36 |
| hp | default with mask | ecoli | random | 0.1 | 300 to 499 | 23 | 16.8 | 1.37 | 0.087 |
| hp | default with mask | ecoli | real yeast, membrane pairs | 1 | 300 to 499 | 16 | 7.6 | 2.10 | 0.0052 |
| hp | default with mask | ecoli | real yeast, membrane pairs | 0.1 | pooled | 4 | 3.1 | 1.27 | 0.38 |
| hp | default with mask | ecoli | real yeast, membrane pairs | 0.1 | under 150 | 1 | 0.6 | 1.58 | 0.47 |
| hp | default with mask | ecoli | real yeast, membrane pairs | 0.1 | 300 to 499 | 2 | 0.8 | 2.63 | 0.18 |
| hp | default with mask | yeast | shuffled E. coli | 0.1 | under 150 | 18 | 11.9 | 1.51 | 0.059 |
| hp | default with mask | yeast | real E. coli, membrane pairs | 0.1 | 150 to 299 | 1 | 0.8 | 1.30 | 0.54 |
| hp | default with mask | yeast | real E. coli, membrane pairs | 0.1 | 500 and more | 1 | 0.4 | 2.25 | 0.36 |

## Known-answer control, random queries on random databases

| alphabet | database | E ≤ | group | pairs, default | pairs, region-scaled | pairs, region-scaled with mask | pairs, default with mask | default | region-scaled | region-scaled with mask | default with mask | within 5% |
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
