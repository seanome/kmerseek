# 0.6.1 release image

`docker.io/olgabot/kmerseek:0.6.1`, the same image as
`docker.io/olgabot/kmerseek@sha256:5ec2c638d15d80e4b3ccee99e684eeaa2c64420f3b719615923190c4b04a66cb`
and as the commit tag `0.6.1-84cda78`. It is Linux amd64.

It was built from the release commit's files and the repository's `Dockerfile`. The
Dockerfile sets no labels, so the build command adds them; the Rust release build took
3 minutes 46 seconds:

```bash
commit=$(git rev-parse 'v0.6.1^{commit}')   # 84cda781b2d3db4ad26f0b317b39bc07ed7b461f
mkdir build && git archive v0.6.1 | tar -x -C build && cd build
docker buildx build --platform linux/amd64 --load \
  --label org.opencontainers.image.version=0.6.1 \
  --label org.opencontainers.image.revision="$commit" \
  --label org.opencontainers.image.source=https://github.com/seanome/kmerseek \
  -t olgabot/kmerseek:0.6.1-84cda78 .
```

## Test on Sherlock

Sherlock job 56890245 ran the committed `scripts/check_release_image.sh` and
`scripts/check_release_image.py` (their SHA-256 sums are in the provenance file below) on
2 CPUs and 2 GiB, in 55 seconds with 759 MiB peak memory. It pulled the image by its digest
with Apptainer, then:

1. Checked that the input files came from the release commit (`git archive` writes the
   commit into the archive) and that the image's labels and `kmerseek --version` say 0.6.1
   at that commit. The labels only repeat what the build command was given.
2. Indexed the 25 BCL-2-like test proteins and searched them against themselves, at the
   default `--max-evalue 10` and with no E-value cutoff (the default minimum of 2 shared
   k-mers still applies, which is why protein20 has 32 of the 600 possible pairs):

   | Alphabet | k | Pairs at E <= 10 | Pairs with no E-value cutoff |
   |---|---:|---:|---:|
   | hp_lehninger2 | 12 | 217 | 590 |
   | gbmr4 | 10 | 210 | 572 |
   | protein20 | 5 | 32 | 32 |

   The default output holds the pairs whose lowest E-value is at most 10, with all their
   rows, and the counts equal the [0.6.0 image's](../release-0.6.0-image.md): these
   searches do not chain.
3. Searched CED-9 against the 25 proteins exactly. All 331 rows of
   `scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv` match in every one of the 52
   columns; numbers agree to 1 part in a billion (two columns differ in the last digit
   between Linux and macOS).
4. Ran the chained search of `test_cli_chaining_never_drops_a_pair` (hp, k12, chaining at
   gap 100 and shift 50, `--max-evalue 1e-3`). It keeps the BCL-xL/BOK pair at
   E = 4.70e-4, which 0.6.0 drops, so this step tells a 0.6.1 build from a 0.6.0 one. It does
   not tell 0.6.1 from the commits just before it that already had this rule.
5. Checked that `--max-evalue 0` is refused with the parser's message.

These checks show the image runs code that behaves as 0.6.1 does on these searches; they
are not an accuracy benchmark. The earlier job 56884632, run before these scripts were
committed, used the 0.6.0 scripts with 0.6.1's version and commit written in and gave the
same counts.

Evidence: [summary](../validation/0.6.1/image/summary.txt),
[pair and row counts](../validation/0.6.1/image/pairs.tsv),
[job time and memory](../validation/0.6.1/image/job-resources.tsv),
[image labels](../validation/0.6.1/image/image-metadata.json),
[provenance](../validation/0.6.1/image/provenance.txt),
[version](../validation/0.6.1/image/version.txt),
[refused cutoff](../validation/0.6.1/image/invalid-cutoff.txt).

To rerun, use the two scripts from `main` (the `v0.6.1` tag has only the 0.6.0 ones). Put
`check_release_image.py` and `inputs.tar.gz` in one folder on `$SCRATCH`; make the archive with

```bash
git archive --format=tar.gz -o inputs.tar.gz v0.6.1 \
  tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz \
  tests/testdata/fasta/ced9.fasta scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv
```

then, from a Sherlock login node (the script asks for its own CPUs, memory and time):

```bash
sbatch scripts/check_release_image.sh <folder> docker://olgabot/kmerseek@sha256:5ec2c638d15d80e4b3ccee99e684eeaa2c64420f3b719615923190c4b04a66cb 0.6.1 84cda781b2d3db4ad26f0b317b39bc07ed7b461f
```

## Chance hits among the shuffles

![Shuffle pairs counted over expected at three E-value cutoffs, and the lengths of the regions behind them](../images/release_0_6_1_shuffle_chance_hits_25_bcl2.png)

The [release check](check.md) searched the 25 proteins, without chaining, against those 25
and 500 shuffles: 20 of each protein, each keeping its protein's counts of adjacent residue
pairs (hp_lehninger2 k15, gbmr4 k10, protein20 k5). An E-value is the number of chance hits
a query is expected to have at that score or better in this 525-protein database. A query's
own 20 shuffles are left out, because they keep short exact stretches of the query, which
leaves 12,000 query-shuffle pairs; with right E-values about 25 × x × 480/525 of them have
a lowest E-value of x or less. Only pairs sharing at least 2 k-mers get an E-value at all
(the default `--min-shared-kmers 2`):

| Lowest E-value at most | Expected | hp_lehninger2 | gbmr4 | protein20 |
|---|---:|---:|---:|---:|
| 10 | 228.6 | 217 | 225 | 94 |
| 1 | 22.9 | 30 | 21 | 4 |
| 0.1 | 2.3 | 2 | 3 | 0 |
| Pairs sharing 2 k-mers | | 6,726 | 10,470 | 206 |

For hp_lehninger2 and gbmr4 the counts fall inside the range a right E-value gives
(panel a). protein20 has far fewer, but only 206 of its 12,000 pairs share 2 k-mers, and 94
of those 206 have E <= 10. That points to the shared k-mer minimum removing pairs before
they are scored, not to cautious E-values; whether protein20's E-values are right needs a
count with that minimum lowered. The regions behind these hits
(panel b) are 25 to 101 residues for hp_lehninger2, 12 to 62 for gbmr4 (76 of 226 at most
20) and 5 to 7 for protein20, so at protein20 k5 every chance hit is a short region. The
database is small, so this says nothing about E-values below about 0.1.

Counts: `check_56844794_chance_hits.tsv` and `check_56844794_chance_hits_region_lengths.tsv`,
from `scripts/count_shuffle_chance_hits.py` run on job 56844794's search output; figure:
`scripts/plot_shuffle_chance_hits.py`.

The known error is in chained regions: for a chain whose summed score (the regions' scores
added, less the size of the search, in natural-log units) is below r − 1, where r is the
number of regions, the chain formula gives E-values lower than the true chance
([the check](check.md)).
