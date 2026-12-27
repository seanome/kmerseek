# Starting the E-value fit at the score of one k-mer

`--ka-fit-from one-kmer` against the default, scored as [decision_rule.md](decision_rule.md)
says. Results so far: polarity4 at k = 12 on E. coli. The other alphabets are running.

## polarity4, k = 12, E. coli

![Chance pairs found over expected, polarity4 k = 12 on E. coli, default fit and one-kmer fit](figures/found_over_expected_polarity4_k12_ecoli.png)

Rule region-length-scaled, no mask. With the default, E-values are far too high: 0.8% to 1.8%
of the expected chance pairs are found at E-values above 1 (shuffled and reversed queries).
With `one-kmer`, 74% to 110%. Random sequences on a random database do not change, because
their fit already started above one k-mer.

| Rule | Mask | Readings above 1.25 of 40, default | one-kmer | Distance from 1, default | one-kmer |
|---|---|---|---|---|---|
| region-length-scaled | no | 9 | 10 | 3.446 | 0.278 |
| region-length-scaled | yes | 9 | 10 | 3.521 | 0.235 |
| region-scaled | no | 9 | 10 | 3.535 | 0.242 |
| region-scaled | yes | 9 | 11 | 3.528 | 0.190 |
| region-database | no | 8 | 11 | 3.515 | 0.620 |
| region-database | yes | 7 | 10 | 3.516 | 0.535 |

The decision rule counts readings above 1.25 before it looks at the distance, so by the rule
as written `one-kmer` is worse in all six settings, by one to three readings. A fit that finds almost no
chance pairs cannot exceed 1.25 on those queries, so the rule favours it. The rule was not
changed after this was seen; both columns are reported.

Control: the test build with the default gives the same fits and hits as the build PR 198
used, for region-length-scaled with and without the mask.

Tables: `polarity4_k12_ecoli_before.tsv` (from PR 198), `polarity4_k12_ecoli_after.tsv`,
`compare_ecoli_polarity4_k12.tsv`. The test build is commit 0de5b264 on
`claude/evalue-from-one-kmer-combined`. Scripts: `scripts/evalue_check/`, run in a folder
that also holds PR 198's scripts of that name.
