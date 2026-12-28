# Match and mismatch scores in bits, per alphabet

When search extends a region, it scores a match +1 and by default a mismatch −2, in every
alphabet. This page works out what a match and a mismatch are worth in bits in each of the 24
alphabets, and which mismatch penalty follows from that. Nothing in `kmerseek search` or `kmerseek index` uses these
values: the default penalty is still 2.

![Panel a: calculated mismatch penalty per alphabet, with the default of 2 marked. Panel b: SCOPe40 score at the default and at the nearest tested penalties](bit_scores_pfam_scope40.png)

In panel a equal steps are equal ratios: from 0.1 to 0.2 is as far as from 1 to 2. Panel b
compares searches at one k per alphabet, the k at which a penalty of 2 scored best.

## Recommendation

**Do not change the default yet. Test the larger alphabets once more, at their short k, with
penalties from the calculated one up to just under 2. Keep 2 for the hydrophobic-polar (HP)
alphabets.**

SCOPe40 searches at nearby penalties already exist, so the first test is done (panel b). The
give-up margin was 4 times the penalty in all of them, so they test the two together.

- **Nine alphabets gain clearly at short k:** protein20, uniprot18, hsdm17, wass14, mmseqs12,
  sdm12, dayhoff6, wwmj5 and polarity4. Both tested penalties next to the calculated one
  score 1.4 to 2.8 times what 2 does.
- **The gain shrinks as k grows.** At the longest k it is about 5% or less in most of the nine,
  but still 20% in protein20 and 11% in wwmj5:

  | Alphabet | Shortest k | Middle k | Longest k with a fit |
  |---|---|---|---|
  | protein20 | k = 4: 2.0 and 2.1 times | k = 5: 1.7 and 1.7 | k = 6: 1.2 and 1.2 |
  | uniprot18 | k = 4: 2.6 and 2.8 | k = 6: 1.3 and 1.4 | k = 7: 1.05 and 1.05 |
  | mmseqs12 | k = 5: 2.2 and 2.3 | k = 7: 1.3 and 1.3 | k = 9: 1.02 and 1.03 |
  | dayhoff6 | k = 6: 1.9 and 2.1 | k = 10: 1.2 and 1.3 | k = 14: 1.00 and 1.01 |

  Each pair is the score at the closest tested penalty below and above the calculated one,
  divided by the score at 2 and the same k.
- **The HP alphabets do not gain consistently.** The largest gain in panel b is 0.6%. At longer
  k it is at most 5%, on low scores, and it changes sign from one k to the next. For
  hp_pbotc_1st_ed_hpc3 the only penalty tested, 1.05, is far below the calculated 1.52.
- **gbmr4 gains little:** 1% at the k in panel b, and 7% at most (k = 14).
- **Five alphabets were tested only well below their calculated penalty.** funcgroups8,
  aro_hyd_arg_chg_pol5 and aro_hyd_chg_pol4 still score 1.3 to 1.5 times what 2 does.
  massspec18 and gbmr7 score about the same at the k in panel b, but 1.2 times (k = 4) and
  1.4 times (k = 11) at their shortest k.
- **cys2 should not be scored this way.** A match is worth 0.007 bits, so even 1,000 matches
  in a row are worth only 7.

What the next test has to settle:

1. **Which penalty is best.** Ten larger alphabets have a tested penalty on each side of the
   calculated one, and in all ten the higher one scores better at every k. The best penalty
   may therefore lie above the calculated one, but nothing between the higher one and 2 was
   tried.
2. **Whether E-values hold at the new penalties.** The scores in panel b say how well true
   relatives are ranked, not whether an E-value of 1 means one chance hit.

Scores in bits do not make E-values mean the same in every alphabet by themselves. The
E-value already turns a +1/−C score into bits with λ. A new penalty changes which regions
are found and how far they grow.

## The scores

| Quantity | Meaning | Equation |
|---|---|---|
| u | chance that two unrelated residues fall in the same class; can be counted from any database | sum over classes of share² |
| κ | copy rate: how far above chance the residues of related proteins match, from 0 (chance) to 1 (always); Cohen's kappa | measured beforehand, below |
| p | chance that two aligned residues of related proteins fall in the same class | u + κ (1 − u) |
| match | bits for a match | log2(p / u) |
| mismatch | bits for a mismatch | log2((1 − p) / (1 − u)) = log2(1 − κ) |
| penalty | cost of a mismatch when a match scores +1 | −mismatch / match |

These are log-odds scores, the reasoning behind BLOSUM (Altschul 1991). Which proteins in a
new database are related is not known, so κ is fixed per alphabet beforehand, as BLOSUM62 is.
In this table only u changes with the database. (Search counts u for each region.) If κ is
wrong for a database, relatives may be missed, but the λ equation still holds, because it
uses u and the penalty and not κ. The fitted K and r_database belong to one penalty and have
to be fitted again for a new one.

With u from the *E. coli* proteins and κ from Pfam pairs at 20–30% identity:

| Alphabet | u | κ | p | Match (bits) | Mismatch (bits) | Penalty | Bits per position | Same, at a penalty of 2 |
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
| hp_pbotc_1st_ed_hpc3 | 0.489 | 0.433 | 0.710 | 0.540 | −0.820 | 1.52 | 0.146 | 0.10 |
| hp_kyte_doolittle2 | 0.516 | 0.430 | 0.724 | 0.489 | −0.810 | 1.66 | 0.130 | 0.11 |
| hp_lehninger2 | 0.508 | 0.394 | 0.702 | 0.467 | −0.724 | 1.55 | 0.112 | 0.07 |
| hp_lehninger_c_nonpolar2 | 0.511 | 0.401 | 0.707 | 0.469 | −0.740 | 1.58 | 0.115 | 0.08 |
| hp_pbotc_1st_ed2 | 0.500 | 0.439 | 0.719 | 0.525 | −0.834 | 1.59 | 0.144 | 0.11 |
| hp_thomas_dill2 | 0.504 | 0.463 | 0.733 | 0.541 | −0.896 | 1.66 | 0.158 | 0.14 |
| hp_thomas_dill_no_c2 | 0.506 | 0.454 | 0.731 | 0.529 | −0.873 | 1.65 | 0.151 | 0.13 |
| cys2 | 0.977 | 0.208 | 0.982 | 0.007 | −0.336 | 47.76 | 0.001 | none |

"Bits per position" is the average for related proteins at this identity. Below 0, a region
loses score as it grows through a related stretch. That happens at a penalty of 2 in all 15
alphabets with four or more letters. A penalty of 2 suits relatives that match at 99.6% of
positions in protein20 and at 80 to 82% in the HP alphabets.

The whole table, with the other identity ranges, is `bit_scores.tsv`.

κ for one pair, on ten aligned residues of two human proteins:

![Ten aligned residues of BCL2 and BCL-xL, of which six agree, giving a copy rate of 0.56](copy_rate_bcl2_bclxl_bh3.png)

## Choices that move the numbers

- **Identity range.** Closer relatives give a higher penalty: protein20 goes from 0.12 at
  10–20% identity to 0.26 at 40–50%, and hp_thomas_dill2 from 1.48 to 2.08.
- **Class shares.** The `c_opt` column of `kappa_by_alphabet.tsv` in the analysis repository
  (seanome/2024-kmerseek-analysis) takes classes of equal size (u = 1 / classes). With the real shares gbmr7 goes from 0.32 to 1.05,
  hp_lehninger_hpc3 from 0.87 to 1.50 and gbmr4 from 0.67 to 1.13. The other alphabets in
  that file move by 0.3 or less.
- **cys2.** κ averages over protein pairs, and pairs in which neither protein has an aligned
  cysteine are left out (30,373 of 37,085 remain). Counting over positions instead gives 0.32
  in place of 0.21. The match score stays near 0.01 bits.

## What this does not say

- The scores assume that positions are independent and that every match is worth the same. A
  shared rare class (tryptophan in protein20) is better evidence than a shared common one.
- κ was measured over whole Pfam alignments. A region that search finds holds a run of k
  matches and may match more often than that, which would call for a higher penalty.
- u is from *E. coli* and κ from Pfam. With u from the Pfam pairs themselves the penalties
  move by at most 0.09, in the 19 alphabets where that was worked out (not cys2).
- The give-up margin has to change with the penalty. At a margin of 8 and protein20's 0.16,
  an extension gets through 50 mismatches in a row. The SCOPe40 searches used 4 times the
  penalty, so panel b compares penalty and margin together.
- The formula for K (`karlin_altschul_k_theory`) needs a whole-number penalty, so there are
  no calculated E-values at these penalties. `kmerseek calibrate` can fit one.

## How it was checked

- Scores in bits must have λ = ln 2. The solver that search uses gives that at four settings,
  including cys2's u (`src/rust/tests/test_bit_scores.rs`).
- The 21 copy rates that analysis notebooks 230 and 342 had measured in Python come out the
  same to four decimals in the Rust program used here.

## Redraw

`copy_rates.tsv` was measured on the aligned pairs of analysis notebook 230: 163,448 pairs
from the 29,151 families of the Pfam-A 38.2 seed alignments, of which 37,085 are at 20–30%
identity with at least 50 aligned positions. The pair file is not in this repository. It is
written by `scripts/pfam_seed_pair_alignments.py` in seanome/2024-kmerseek-analysis
(SHA-256 `d7a47ffae9976371e005301cff2ac601f7a8ffd14aec96bbb3fbcdf297f9b7b8`); its columns
`family`, `seqid_ali`, `qaln` and `taln`, saved as tab-separated text, are the input:

```bash
cargo run --release --no-default-features --example copy_rates -- pfam_pairs.tsv > docs/bit_scores/copy_rates.tsv
```

`scope40_scores.tsv` holds the same-family scores of the SCOPe40 searches in pull request 229
of that repository: for each of 5,713 query domains, the share of its true relatives ranked
above the first hit from another fold, then the mean. `scripts/scope40_scores_by_penalty.py`
collects them. Then the tables, and the figure:

```bash
cargo run --no-default-features --example bit_score_tables -- docs
```

```bash
cargo run --release --example chance-region-figure --manifest-path docs/chance_regions/figure/Cargo.toml -- --bit-scores docs/bit_scores
```

## Reference

Altschul SF (1991). Amino acid substitution matrices from an information theoretic
perspective. J Mol Biol 219:555-565.
