# Match and mismatch scores in bits, per alphabet

When search extends a region, it scores a match +1 and by default a mismatch −2, in every
alphabet. This page works out what a match and a mismatch are worth in bits in each of the 24
alphabets, and which mismatch penalty follows from that. Nothing in `kmerseek search` or
`kmerseek index` uses these values: the default penalty is still 2.

![The mismatch penalty that suits each of the 24 alphabets, from 0.16 in protein20 to 48 in cys2, with the default of 2 marked](penalty_by_alphabet_pfam_ecoli.png)

Terms used below:

- **Bits** say how strongly something points to related proteins. One bit: twice as likely
  between related proteins as between unrelated ones. Two bits: four times.
- **u** is the chance that two unrelated residues fall in the same class of an alphabet.
- **HP alphabets** sort residues into hydrophobic and polar, some with cysteine apart. Which
  residues count as hydrophobic differs between them: the
  [list of alphabets](https://github.com/seanome/kmerseek/blob/main/README.md#alphabets) has
  the residues of every class.
- **k** is the length of the exact match that a region starts from.
- **Give-up margin** (`--extend-xdrop`, default 8): an extension ends when its score is more
  than this below its best.
- **λ**, **K** and **r_database** turn a score into an E-value. K and r_database are fitted to
  each index; "a fit" below means that this worked. [How a region gets an
  E-value](../evalue.md) explains all three.
- **SCOPe40** is a set of protein domains of known structure, at most 40% identical to each
  other. A domain's true relatives here are those in its SCOPe family.
- **Sensitivity** is the mean share of a domain's true relatives that rank above its first hit
  from another fold, with hits ranked by E-value. The `score` columns of the tables hold it.

## Recommendation

Do not change the default yet. Test the larger alphabets once more, at their short k, with
penalties from the calculated one up to just under 2 and with several give-up margins. Keep 2
for the HP alphabets.

SCOPe40 searches at nearby penalties already exist, so the first test is done:

![Sensitivity at the closest tested penalties divided by the sensitivity at 2, against k, for 23 alphabets. Most large alphabets gain at short k; the HP alphabets do not](gain_by_k_scope40.png)

- Nine alphabets gain at short k: protein20, uniprot18, hsdm17, wass14, mmseqs12, sdm12,
  dayhoff6, wwmj5 and polarity4. At their shortest k, both tested penalties next to the
  calculated one reach 1.4 to 3.7 times the sensitivity at 2.
- The gain shrinks as k grows:

  | Alphabet | Shortest k | Middle k | Longest k with a fit |
  |---|---|---|---|
  | protein20 | k = 4: 2.0 and 2.1 times | k = 5: 1.7 and 1.7 | k = 6: 1.2 and 1.2 |
  | uniprot18 | k = 4: 2.6 and 2.8 | k = 6: 1.3 and 1.4 | k = 7: 1.05 and 1.05 |
  | mmseqs12 | k = 5: 2.2 and 2.3 | k = 7: 1.3 and 1.3 | k = 9: 1.02 and 1.03 |
  | dayhoff6 | k = 6: 1.9 and 2.1 | k = 10: 1.2 and 1.3 | k = 14: 1.00 and 1.01 |

  Each pair is the sensitivity at the closest tested penalty below and above the calculated
  one, divided by the sensitivity at 2 and the same k.
- The default k of protein20 was not tested. kmerseek searches protein20 at k = 10 unless told
  otherwise. protein20 was searched at k = 4 to 8, and at 7 and 8 no penalty had a fit. Hits
  were then ranked by an E-value without the penalty in it, so those searches do not show
  whether the penalty matters.
- Too low a penalty loses. polarity4 at 0.57 is less sensitive than at 2 from k = 14 on, down
  to 0.88 times at k = 19. gbmr4 at 0.758 reaches 0.75 to 0.98 times. The two three-class HP
  alphabets at 1.05 reach 0.32 to 0.87 times. The size of one such loss is uncertain, because
  sensitivity jumps between nearly equal low penalties: hp_pbotc_1st_ed_hpc3 at k = 17 reaches
  0.32 times at 1.053 but 0.49 times at 0.957. The cause was not looked into.
- gbmr4 gains little at 1.662: 7% at most (k = 14).
- The HP alphabets gain little or nothing. At the closest penalties the two-class ones reach
  0.94 to 1.05 times the sensitivity at 2. The steadiest gain is hp_pbotc_1st_ed2 at 1.751:
  better at 10 of 11 k, by 5% at most. The three-class hp_lehninger_hpc3 at 1.666 reaches 0.95
  to 1.04 times.
- Some alphabets have no tested penalty between the calculated one and 2. Among the larger ones
  these are funcgroups8, aro_hyd_arg_chg_pol5, aro_hyd_chg_pol4, massspec18 and gbmr7. Below the
  calculated penalty they still reach 1.2 to 1.5 times the sensitivity at 2 at their shortest k.
  hp_pbotc_1st_ed_hpc3 was tested at 0.957 and 1.053, both far below the calculated 1.52.
- cys2 should not be scored this way. A match is worth 0.007 bits, so even 1,000 matches in a
  row are worth only 7. It was not searched.

What these searches cannot show:

- Penalty and give-up margin changed together. The margin was 4 times the penalty in all of
  them, and in bits that is far tighter than today's: 1.3 bits in protein20 at 0.158, against
  32 at the defaults (8 points of 4.0 bits). The next section shows what this does.
- The margin was an exact tie. Four mismatches in a row should just survive. At decimal
  penalties, rounding ended some of those extensions one mismatch early, and never at 2. In the
  ten larger alphabets with a tested penalty on each side, it did so more often at the lower
  one. The effect on sensitivity was not measured. Versions after 0.6.1 no longer do this.
- No uncertainty was worked out. Every k uses the same 5,713 query domains, so better results
  at several k are not independent. Some differences are tiny: uniprot18 at k = 7 differs by
  0.00003 between its two closest penalties, as much as one domain's share changing by 0.16.
- Searches without a fit are left out: 625 of 1,396. Low penalties lost the most: 221 of 300 at
  the lowest penalty of each alphabet, against 93 of 300 at 2. At the closest tested penalties
  this removed 21 searches that had a fit at 2, none of them in the nine alphabets that gain.
  Ranked by the other E-value, 16 of the 21 were less sensitive than the search at 2.
- Many of the relatives are more distant than 20–30% identity. Of 12,535 sampled same-family
  pairs (at most 15 per family), 51% are at or below 20% and 31% at 20–30%. For relatives at
  10–20% the calculated penalty of protein20 is 0.12, below both tested penalties that had a
  fit (0.142 and 0.211). Searches at 0.064 and 0.070 had none.
- They are not today's defaults. They ran on kmerseek 0.5.0 (protein20 on 0.5.1) with
  `--chain-max-gap 30 --chain-max-shift 10`, which joins nearby regions and is off by default.
  Version 0.6.0 changed the default filters and how u is counted. Within one alphabet the
  settings were the same at every penalty.

What the next test has to settle:

1. Which margin is best. Try about 8 times the penalty and today's margin of 8 as well as 4
   times. Otherwise a low penalty can look bad because of its margin. Use a version after
   0.6.1, where rounding no longer moves the ends of regions, and make new fits: search
   would use the old ones without a warning.
2. Which penalty is best. Ten larger alphabets have a tested penalty on each side of the
   calculated one. In all ten the higher one is more sensitive at every k where both had a fit.
   The best penalty may therefore lie above the calculated one, but the rounding above favours
   the higher one too, and nothing between it and 2 was tried.
3. Whether E-values hold at the new settings. Sensitivity says how well true relatives are
   ranked, not whether an E-value of 1 means one chance hit. A lower penalty leaves more regions
   without λ, and a short margin raises λ (both below).

Scores in bits do not make E-values mean the same in every alphabet by themselves. The
E-value already turns a +1/−C score into bits with λ (C is the mismatch penalty). A new
penalty changes which regions are found and how far they grow.

## What the give-up margin does

Search extends a region outwards from its first k matches. This table shows how much of the
aligned stretch beside such matches an extension keeps, in Pfam pairs at 20–30% identity (first
gap or end of the alignment on either side). The first three columns are at the calculated
penalty.

| Alphabet | Margin 4 × penalty | 8 × penalty | Margin 8 | Defaults: penalty 2, margin 8 |
|---|---|---|---|---|
| protein20 | 27% | 53% | 78% | 2% |
| wass14 | 30% | 55% | 77% | 2% |
| funcgroups8 | 47% | 70% | 79% | 8% |
| gbmr7 | 51% | 74% | 74% | 26% |
| dayhoff6 | 51% | 75% | 81% | 12% |
| polarity4 | 56% | 73% | 75% | 21% |
| hp_lehninger2 | 68% | 81% | 75% | 56% |

At today's defaults a protein20 extension keeps 2% of the related stretch. At the calculated
penalty and 4 times it as margin it keeps 27%, the same as at 4.5 times, and at a margin of 8
it keeps 78%. A larger margin also lets chance regions grow and costs search time. Neither was
measured.

A short margin raises λ too, because extensions end before they can reach a high score. The
E-value uses the λ of an extension that never gives up. The rise in λ on one side of the first k
matches, calculated for unrelated residues:

| Alphabet | Margin 4 × penalty | 4.5 × penalty | 8 × penalty | Margin 8 | Defaults |
|---|---|---|---|---|---|
| protein20 | 25% | 25% | 9% | 0% | 0% |
| wass14 | 28% | 28% | 10% | 0% | 0% |
| funcgroups8 | 20% | 20% | 5% | 0% | 0% |
| gbmr7 | 33% | 24% | 8% | 8% | 0% |
| dayhoff6 | 13% | 11% | 3% | 0% | 0% |
| polarity4 | 21% | 20% | 5% | 3% | 0% |
| hp_lehninger2 | 10% | 8% | 1% | 6% | 1% |

The fitted r_database is one factor per index, so it cannot correct a rise that differs with
each region's u. The effect on the E-values of real searches was not measured. All alphabets are
in `pfam_pair_checks.tsv`. [What chance alone produces on one
diagonal](../chance_regions/README.md) explains the rise at a penalty of 2.

## The scores

| Quantity | Meaning | Equation |
|---|---|---|
| u | chance that two unrelated residues fall in the same class; can be counted from any database | sum over classes of share² |
| κ | copy rate: how far above chance the residues of related proteins match, from 0 (chance) to 1 (always); Cohen's kappa | measured beforehand, below |
| Pr(match \| related) | chance that two aligned residues of related proteins fall in the same class | u + κ (1 − u) |
| match | bits for a match | log2(Pr(match \| related) / u) |
| mismatch | bits for a mismatch | log2((1 − Pr(match \| related)) / (1 − u)) = log2(1 − κ) |
| penalty | cost of a mismatch when a match scores +1 | −mismatch / match |

Each score is the logarithm of how much more often related proteins show a match (or a
mismatch) than unrelated ones do: a log-odds score, as in BLOSUM (Altschul 1991). Which proteins
in a new database are related is not known, so κ is fixed per alphabet beforehand, as BLOSUM62
is.
Of the two inputs, u and κ, only u is counted again for a new database; the match score and
the penalty then follow from it. (Search counts u for each region.) If κ is wrong for a
database, relatives may be missed, but the λ equation still holds if the margin is wide enough
(see above), because it uses u and the penalty and not κ. The fitted K and r_database belong to
one penalty and have to be fitted again for a new one.

λ exists only while u is below C / (1 + C). That limit is 0.667 at a penalty of 2, but 0.137
at the calculated penalty of protein20, 0.355 in dayhoff6, 0.455 in polarity4 and 0.511 in
gbmr7. A region with u above it gets no Karlin-Altschul E-value and is ranked by an [E-value
from its longest exact run](../evalue.md) instead. With u counted over the aligned positions of
each Pfam pair at 20–30% identity, 15.0% of pairs are above the limit in gbmr7 and 5.7% in
polarity4 (0.2% and 0.1% at a penalty of 2). In the other alphabets it is 3.1% or less, except
cys2.

Search counts u for each region, and regions pass the limit more often than whole pairs do. At
the calculated penalty and the shortest k searched, about two thirds of the regions between
related Pfam pairs have no λ in gbmr7 and polarity4 (17% and 9% at a penalty of 2). A few
repetitive pairs supply many of these: for the highest-scoring region of each pair it is 19% and
8%. This was counted once, on 9,000 pairs, with a copy of the search's rule for u; no program
here repeats it.

With u from the *E. coli* proteins and κ from Pfam pairs at 20–30% identity:

| Alphabet | u | κ | Pr(match \| related) | Match (bits) | Mismatch (bits) | Penalty | Average score per position (bits) | Same, at a penalty of 2 |
|---|---|---|---|---|---|---|---|---|
| protein20 | 0.061 | 0.199 | 0.248 | 2.018 | −0.320 | 0.16 | 0.260 | −5.06 |
| massspec18 | 0.078 | 0.217 | 0.278 | 1.836 | −0.353 | 0.19 | 0.256 | −4.28 |
| uniprot18 | 0.071 | 0.198 | 0.255 | 1.839 | −0.317 | 0.17 | 0.232 | −4.71 |
| hsdm17 | 0.103 | 0.244 | 0.322 | 1.647 | −0.404 | 0.25 | 0.256 | −3.38 |
| wass14 | 0.094 | 0.201 | 0.276 | 1.552 | −0.324 | 0.21 | 0.195 | −3.98 |
| mmseqs12 | 0.120 | 0.260 | 0.348 | 1.542 | −0.434 | 0.28 | 0.254 | −2.91 |
| sdm12 | 0.146 | 0.283 | 0.388 | 1.411 | −0.480 | 0.34 | 0.253 | −2.30 |
| funcgroups8 | 0.219 | 0.267 | 0.428 | 0.964 | −0.448 | 0.46 | 0.156 | −1.53 |
| gbmr7 | 0.439 | 0.257 | 0.583 | 0.410 | −0.429 | 1.05 | 0.060 | −0.24 |
| dayhoff6 | 0.235 | 0.330 | 0.488 | 1.052 | −0.579 | 0.55 | 0.217 | −1.08 |
| aro_hyd_arg_chg_pol5 | 0.285 | 0.313 | 0.508 | 0.836 | −0.541 | 0.65 | 0.159 | −0.81 |
| wwmj5 | 0.243 | 0.326 | 0.490 | 1.011 | −0.570 | 0.56 | 0.205 | −1.04 |
| aro_hyd_chg_pol4 | 0.302 | 0.329 | 0.531 | 0.817 | −0.575 | 0.70 | 0.164 | −0.66 |
| gbmr4 | 0.403 | 0.426 | 0.657 | 0.705 | −0.800 | 1.13 | 0.189 | −0.03 |
| polarity4 | 0.367 | 0.284 | 0.546 | 0.576 | −0.481 | 0.84 | 0.096 | −0.46 |
| hp_lehninger_hpc3 | 0.498 | 0.397 | 0.697 | 0.486 | −0.730 | 1.50 | 0.118 | 0.06 |
| hp_pbotc_1st_ed_hpc3 | 0.489 | 0.434 | 0.710 | 0.540 | −0.820 | 1.52 | 0.146 | 0.10 |
| hp_kyte_doolittle2 | 0.516 | 0.430 | 0.724 | 0.489 | −0.810 | 1.66 | 0.130 | 0.11 |
| hp_lehninger2 | 0.508 | 0.394 | 0.702 | 0.467 | −0.724 | 1.55 | 0.112 | 0.07 |
| hp_lehninger_c_nonpolar2 | 0.511 | 0.401 | 0.707 | 0.469 | −0.740 | 1.58 | 0.115 | 0.08 |
| hp_pbotc_1st_ed2 | 0.500 | 0.439 | 0.719 | 0.525 | −0.834 | 1.59 | 0.144 | 0.11 |
| hp_thomas_dill2 | 0.504 | 0.463 | 0.733 | 0.541 | −0.896 | 1.66 | 0.158 | 0.14 |
| hp_thomas_dill_no_c2 | 0.506 | 0.454 | 0.731 | 0.529 | −0.873 | 1.65 | 0.151 | 0.13 |
| cys2 | 0.977 | 0.208 | 0.982 | 0.007 | −0.336 | 47.76 | 0.001 | none |

The match and mismatch bits hold at the calculated penalty. At today's penalty of 2 a match is
worth λ / ln 2 bits, which is 4.0 in protein20, 2.0 in dayhoff6, 1.1 in gbmr4 and 0.66 in
hp_lehninger2.

The average score is for related proteins at this identity. Below 0, a region loses score as it
grows through a related stretch. That happens at a penalty of 2 in all 15
alphabets with four or more letters. A penalty of 2 suits relatives that match at 99.6% of
positions in protein20 and at 80 to 82% in the HP alphabets.

cys2 has none, because its u is above 0.667. The average is at most the "bits per position" of
the [two-letter explainer](../two_letters_explainer.html), which also counts that a match in a
rare class says more than one in a common class.

The whole table, with the other identity ranges, is `bit_scores.tsv`. Its columns ending in
`_at_default` are for a penalty of 2. `match_rate_suited_by_default` is the share of matching
positions for which 2 would be the best penalty. `mismatches_survived` is how many mismatches in
a row an extension gets through at the calculated penalty and the default margin of 8.

κ for one pair, on part of the BH1 motif of two human proteins:

![Eleven aligned positions of BCL2 and BAX, one of them a gap; seven of the other ten agree, giving a copy rate of 0.66](copy_rate_bcl2_bax_bh1.png)

## Choices that move the numbers

- **Identity range.** Closer relatives give a higher penalty: protein20 goes from 0.12 at
  10–20% identity to 0.26 at 40–50%, and hp_thomas_dill2 from 1.48 to 2.08. In protein20 the
  same class means the same residue, so choosing pairs at 20–30% identity nearly fixes κ: any
  such pairs give a penalty of about 0.13 to 0.18.
- **Class shares.** Two other pages show best penalties for classes of equal size (u = 1 /
  classes): the [two-letter explainer](../two_letters_explainer.html) (Figure 6, C_best) and
  the [alphabet sweep explainer](../alphabet_sweep_explainer.html). With the real shares gbmr7
  goes from the 0.32 of the second page to 1.05, hp_lehninger_hpc3 from 0.87 to 1.50 and
  gbmr4 from 0.67 to 1.13. The other alphabets with a κ on that page move by 0.3 or less.
  funcgroups8 had none there and stands at the default of 2; here it gets 0.46.
- **cys2.** κ averages over protein pairs, and pairs in which neither protein has an aligned
  cysteine are left out (30,373 of 37,085 remain). Pooling the counts of all pairs instead
  gives 0.33 in place of 0.21 (`copy_rate_pooled` in `pfam_pair_checks.tsv`).
  The match score stays near 0.01 bits.

## What this does not say

- The scores assume that positions are independent and that every match is worth the same. A
  shared rare class (tryptophan in protein20) is better evidence than a shared common one.
- κ was measured over whole Pfam alignments. A region that search finds holds a run of k
  matches and may match more often than that, which would call for a higher penalty.
- u is from *E. coli* and κ from Pfam. With u from the Pfam pairs themselves the penalties move
  by at most 0.07, and in cys2 from 48 to 40.
- No search has tried a low penalty with a margin of 8. At protein20's calculated 0.158 it gets
  through 50 mismatches in a row, but in bits it is worth 16, half of the 32 at the defaults.
- K is fitted at every penalty, 2 included. `kmerseek search` fits it when the index has no fit
  for the penalty; `kmerseek index` and `kmerseek calibrate` store one in the index. The fit
  can be refused, as in the 625 searches above. The penalty then changes which regions are
  found, but has no part in the E-value that ranks them.

## How it was checked

- Scores in bits must have λ = ln 2. The solver that search uses gives that for every
  alphabet and identity range (`src/rust/tests/test_bit_scores.rs`). The same tests rebuild
  `bit_scores.tsv` and `scope40_near_calculated.tsv`.
- Two simulations of extensions, written separately in Python, gave the same rises in λ to
  within 1 percentage point. A third script gave the same shares kept in protein20.
- The 21 copy rates that analysis notebooks 230 and 342 had measured in Python come out the
  same to four decimals in the Rust program used here.

## Redraw

`copy_rates.tsv` was measured on the aligned pairs of analysis notebook 230: 163,448 pairs
from 29,151 of the 30,134 families of the Pfam-A 38.2 seed alignments, at most 6 drawn at random
from each family. Of these, 37,085 are at 20–30% identity with at least 50 aligned positions. The
pair file is not in this repository. It is written as
`230_pfam_seed_pair_alignments.parquet` by `scripts/pfam_seed_pair_alignments.py` in
seanome/2024-kmerseek-analysis (SHA-256
`d7a47ffae9976371e005301cff2ac601f7a8ffd14aec96bbb3fbcdf297f9b7b8`). Its columns `family`,
`seqid_ali`, `qaln` and `taln`, saved as tab-separated text (SHA-256
`28971f49417dd91d2bf4e16d361c3439b534838ecb77cfd10c52d42163313bf8`), are the input:

```bash
cargo run --release --no-default-features --example copy_rates -- pfam_pairs.tsv docs/bit_scores/copy_rates.tsv
```

`scope40_scores.tsv` holds the same-family sensitivity of the SCOPe40 searches in pull request 229
of that repository: for each of 5,713 query domains, the share of its true relatives ranked
above the first hit from another fold, then the mean. `scripts/scope40_scores_by_penalty.py`
collects them. The identities of the SCOPe40 pairs are in `scope40_pair_identity.tsv.gz`
there. Then the tables, the checks on the Pfam pairs, and the three figures:

```bash
cargo run --no-default-features --example bit_score_tables -- docs
```

```bash
cargo run --release --no-default-features --example pfam_pair_checks -- pfam_pairs.tsv docs/bit_scores
```

```bash
cargo run --release --example chance-region-figure --manifest-path docs/chance_regions/figure/Cargo.toml -- --bit-scores docs/bit_scores
```

## Reference

Altschul, Stephen F. 1991. "Amino Acid Substitution Matrices from an Information Theoretic
Perspective." *Journal of Molecular Biology* 219 (3): 555–65.
https://doi.org/10.1016/0022-2836(91)90193-A.
