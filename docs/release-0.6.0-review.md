# 0.6.0 review and fixes

Two independent review rounds covered the release branch against `main`
(`337484a7d9b42f3570d9052114e0e01e61fa0bce`). Each round used fresh Rust and analysis
reviewers. The second round did not receive the first round's findings.

| Round | Findings | Fixed | Not changed | Reviewed commit |
|---|---:|---:|---:|---|
| 1 | 4 | 4 | 0 | `efb53463cc5a21d4257ae6451da603269c507c2f` |
| 2 | 1 | 1 | 0 | `c358306bdea9c4b76a65c32bcb8a82e89c68908f` |

## What changed

Round one found and fixed:

- Two Rust doc comments called `pair` the default. They now say `region-length-scaled`.
  Commit `03ea6b93a3d275469c7b3f9a85d73323bd67713d` fixes PR 177; the release includes it.
- Both profiling summaries selected one extra pair at exact percentile boundaries.
  With 100 distinct E-values, they now select one pair for the lowest 1% and ten for
  the lowest 10%. Boundary ties remain included, and the output reports each group's
  actual pair count. Empty baseline results fail with an explicit error.
- A display cap selected different targets when E-value and containment tied.
  Target name now breaks those ties.
- Generated SVGs contained trailing whitespace. The cleanup changes no SVG content
  when whitespace is ignored.

The analysis and SVG fixes are in `c358306bdea9c4b76a65c32bcb8a82e89c68908f`.

Round two found one README sentence that still described whole-protein composition as
being the default. It now distinguishes the stored rule, the new `region-length-scaled`
default, and the explicit `pair` option. Commit
`b5aa37809d8f5cc30a8a0e4e1e7a38c5f800cb06` fixes PR 177; merge
`5be2344625eb10418abadecd243b9f0cf80f8cb1` propagates it into the release.
This last documentation fix has not received a third independent review.

## Evidence and limits

- Before review, local Rust checks passed: 431 library tests, four binary tests and
  nine documentation tests. Four figure-generation tests were ignored.
- After round one's changes, all 116 Python tests passed with the built binary available;
  no tests were skipped. The new tests execute the actual batch-script summaries on
  one, 100 and 101 distinct pairs, complete ties, and empty input. Display-cap tests
  use three Python hash seeds.
- All nine Rust documentation tests passed after the doc-comment changes. Formatting,
  shell syntax, full-diff whitespace, and duplicate Python definition checks passed.
- Required Clippy configuration passed with warnings treated as errors. The additional
  pedantic/nursery pass completed but emitted repository-wide warnings; it was not clean.
  Its suggestion to compare a region's start with its own end was rejected: the merge
  must compare that start with the preceding region's end.
- Rust source reviews checked stored rule and calibration-key separation, composition
  counts, borrowed deserialization against bincode 1.3.3, run-step numerical boundaries,
  scoring precedence, filter paths, CLI validation and the Rust 1.82 minimum version.
- Analysis reviewers independently counted 331 fixture rows, 25 targets, 331 `run_step`
  values, and the documented leading target order. FASTA and family counts support
  denominators of 90 family pairs, 510 other real pairs and 12,000 eligible decoy pairs.
- The [validation report](release-0.6.0-validation.md) records the completed Sherlock
  comparison, its source commits and its statistical limitations. Reviewers did not
  rerun that comparison or regenerate every scientific figure. The small database does
  not establish general calibration.

CI results are attached to the release PR's current head. Source reviews and local tests
are separate evidence; passing checks on an earlier head do not certify later changes.
No release tag or image was published by this work.
