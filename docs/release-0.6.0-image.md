# 0.6.0 release image verification

The Linux amd64 image built successfully from release commit
`7adb89aa9c011fbe3d2e28b052d59ab53cc590d2`. Its optimized Rust build took 3m27s.
The image reports `kmerseek 0.6.0`, and its version and source-commit labels match.

Published image: `docker.io/olgabot/kmerseek:0.6.0`.

Immutable image: `docker.io/olgabot/kmerseek@sha256:9f804041d62c3b5663b6b7fcb6b2ed62d21c0c18a53c1f186466028f9aecb8d6`.

The commit-specific candidate and stable tag resolve to that same digest. Sherlock tested
the image by digest with Apptainer 1.5.5. Job 56171248 completed successfully in 34 seconds
with peak memory 771,364 KiB (753 MiB), using two CPUs and a 2 GiB allocation.

## What passed

The test indexed the 25-protein BCL-2 fixture and searched those same 25 proteins. Self
matches were excluded. Disabling the E-value cap retains other search filters, including
the default minimum of two shared k-mers, so its pair count need not be all 600 ordered
nonself pairs.

| Alphabet | k | Pairs at default E ≤ 10 | Pairs with E-value cap disabled |
|---|---:|---:|---:|
| hp_lehninger2 | 12 | 217 | 590 |
| gbmr4 | 10 | 210 | 572 |
| protein20 | 5 | 32 | 32 |

For each alphabet, the default output contains exactly the pairs whose minimum E-value
passes the cutoff, and every retained row matches the corresponding uncapped output.
The validator checks alphabet, k-size, scaling, composition rule and removed columns.
An independent count using query and target names agrees with the validator's MD5-based
pair counts. These small-fixture counts verify software behavior, not general accuracy
or E-value calibration.

The separate CED-9 exact search reproduced all 331 committed rows across 25 targets.
Coordinates and E-values match the pinned fixture; every source is `run_step`.
The invalid-cutoff check requires exit code 2 and the expected parser message, so an
unrelated crash cannot count as success.

The [summary](validation/0.6.0/image/summary.txt),
[image labels](validation/0.6.0/image/image-metadata.json),
[provenance](validation/0.6.0/image/provenance.txt), and
[pair counts](validation/0.6.0/image/pairs.tsv) are committed. The GitHub release also
carries the full test outputs and scripts as a verification archive.

## Review and corrections

| Round | Findings | Fixed | Not changed | Reviewed commit |
|---|---:|---:|---:|---|
| 1 | 3 | 3 | 0 | `6e22cc90` |
| 2 | 1 | 1 | 0 | `438ceb6c` |

Round one found two false-pass cases (corrupted retained rows and mislabeled alphabets)
and a source-provenance gap. Round two found that any runtime failure could satisfy the
invalid-cutoff guard. All were fixed; the final guard fix has not had a third review.

The first cluster run, job 56171150, failed a checker assumption rather than the image:
CED-9 alone has no protein20 k=5 hits under the default minimum of two shared k-mers.
Each of its three matching targets shares only one 5-mer. The cross-alphabet test now
uses all 25 queries. CED-9 remains the separate exact-search regression fixture.
This runtime-discovered query correction has not had another independent review; the
corrected complete test passed on Sherlock.

All 128 Python tests pass, including adversarial checks for wrong coordinates, E-values,
duplicate rows, alphabet, k-size, commit labels, mutable tags and unrelated failures.
Shell syntax passes. No Rust source changed in this verification PR.

## Reproduce

Use the scripts at the `v0.6.1` tag (PR 180 added them after `v0.6.0` was tagged),
`scripts/check_release_0_6_0_image.sh` and
`scripts/check_release_0_6_0_image.py`; job 56171248 ran those. (The script on `main`,
`scripts/check_release_image.sh`, also runs a chained search whose result 0.6.1 changed, so it
fails a 0.6.0 image by design.) From a Sherlock login node, in an allocation with `-c 2`:
`bash scripts/check_release_0_6_0_image.sh <folder> docker://olgabot/kmerseek@sha256:9f804041d62c3b5663b6b7fcb6b2ed62d21c0c18a53c1f186466028f9aecb8d6`.
The folder holds `check_release_0_6_0_image.py` and `inputs.tar.gz`. The input archive is made
with `git archive v0.6.0` over the two FASTA fixtures named in the shell script and
`scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv`, then gzip-compressed. The script stages
inputs and the container into node-local scratch and copies evidence out before validation.
