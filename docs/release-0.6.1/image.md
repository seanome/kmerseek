# 0.6.1 release image

`docker.io/olgabot/kmerseek:0.6.1`, the same image as
`docker.io/olgabot/kmerseek@sha256:5ec2c638d15d80e4b3ccee99e684eeaa2c64420f3b719615923190c4b04a66cb`
and as the commit tag `0.6.1-84cda78`.

The image is Linux amd64. It was built with `docker buildx build --platform linux/amd64` from
`git archive v0.6.1` (release commit `84cda781b2d3db4ad26f0b317b39bc07ed7b461f`) and the
repository's `Dockerfile`; the Rust release build took 3 minutes 46 seconds. Its labels give
the version (`0.6.1`), the source commit and the repository, and `kmerseek --version` prints
`kmerseek 0.6.1`.

## Test on Sherlock

Sherlock job 56884632 pulled the image by its digest with Apptainer and ran
`scripts/check_release_image.sh` (2 CPUs, 2 GB; 57 seconds, 753 MB peak memory). It indexed the
25 BCL-2-like test proteins and searched them against themselves, at the default
`--max-evalue 10` and with no cutoff:

| Alphabet | k | Pairs at E <= 10 | Pairs with no cutoff |
|---|---:|---:|---:|
| hp_lehninger2 | 12 | 217 | 590 |
| gbmr4 | 10 | 210 | 572 |
| protein20 | 5 | 32 | 32 |

These are the same counts as the 0.6.0 image ([0.6.0 image](../release-0.6.0-image.md)), as
expected: these searches do not chain, and 0.6.1 changes output only with `--chain-max-gap`.
For each alphabet the default output holds exactly the pairs whose lowest E-value is at most
10, with every one of their rows. The exact CED-9 search reproduced all 331 committed rows of
`scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv`, coordinates and E-values included, and
`--max-evalue 0` was refused with the parser's message. These checks show the image runs the
release code; they are not an accuracy benchmark.

Evidence: [summary](../validation/0.6.1/image/summary.txt),
[image labels](../validation/0.6.1/image/image-metadata.json),
[provenance](../validation/0.6.1/image/provenance.txt),
[version](../validation/0.6.1/image/version.txt),
[refused cutoff](../validation/0.6.1/image/invalid-cutoff.txt).

To rerun, inside a Sherlock Slurm allocation:
`scripts/check_release_image.sh <folder> docker://olgabot/kmerseek@sha256:5ec2c638d15d80e4b3ccee99e684eeaa2c64420f3b719615923190c4b04a66cb 0.6.1 84cda781b2d3db4ad26f0b317b39bc07ed7b461f`.
The folder holds `check_release_image.py` and `inputs.tar.gz`, made with
`git archive --format=tar.gz v0.6.1` over the two FASTA files named in the script and the CED-9
fixture above. Job 56884632 ran the 0.6.0 script with these two values written in; this
script takes them as arguments and is otherwise the same.

## Chance hits among the shuffles

The [release check](check.md) searched the same 25 proteins, without chaining, against those
25 and 500 dipeptide shuffles (hp_lehninger2 k15, gbmr4 k10, protein20 k5, each index with its
own Karlin-Altschul fit). An E-value is the number of chance hits expected per query at that
score or better, so if the E-values are right, about 25 × x × 500/525 shuffle pairs should
have a lowest E-value of x or less. Counted from the job 56844794 output:

| Lowest E-value at most | Expected | hp_lehninger2 | gbmr4 | protein20 |
|---|---:|---:|---:|---:|
| 10 | 238 | 227 | 234 | 174 |
| 1 | 23.8 | 31 | 24 | 14 |
| 0.1 | 2.4 | 2 | 3 | 0 |

Single regions are close to their E-values down to E = 0.1, and protein20's are on the
cautious side. The regions behind these hits are not mostly short ones: for hp_lehninger2,
every shuffle region at E <= 10 is longer than 20 residues. The database is small, so this
says nothing about E-values below about 0.1. The known error is elsewhere: for chains whose
summed score is below r − 1 (r regions), the chain formula gives E-values lower than the true
chance ([the check](check.md)).
