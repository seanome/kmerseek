# 0.6.0 release validation

The review fixes from PRs 174–177 are propagated through the release stack. The release
changelog conflict is resolved. PR 173's fitted run E-value remains excluded.
The [two-round review report](release-0.6.0-review.md) records the independent reviews,
confirmed fixes and checks.

## Filter comparison on Sherlock

The pinned builds and full counts are in [commits.txt](validation/0.6.0/commits.txt) and
[kept.tsv](validation/0.6.0/kept.tsv). Job 56165941 completed successfully on 2026-12-17.
The comparison uses 25 real proteins plus 500 dipeptide shuffles. A query's own 20 shuffles
are excluded from the decoy count. The 90 BCL-2-family pairs are ordered pairs among ten
proteins with a Pfam Bcl-2 domain; the other 510 ordered real pairs are counted separately.
These are default extended searches, with a fit built separately for each alphabet.

| Alphabet and k | BCL-2 pairs: old → E ≤ 10 (of 90) | Other real pairs: old → E ≤ 10 (of 510) | Decoy pairs: old → E ≤ 10 (of 12,000) |
|---|---:|---:|---:|
| hp_lehninger2, 15 | 72 → 19 | 311 → 12 | 6,597 → 217 |
| gbmr4, 10 | 85 → 39 | 443 → 17 | 9,303 → 225 |
| protein20, 5 | 20 → 20 | 12 → 4 | 206 → 94 |

The cutoff reduces chance matches, but also removes real family pairs. These measurements
are not the earlier exact-search calibration experiment. Protein20's fit warned that it
used only seven bins; this small family-rich database does not establish general calibration.

The DSPP example has E = 3.3: it exceeds a significance cutoff of 1 but is retained by the
default reporting cutoff of 10. CLI help and release notes now make that distinction.

The validation script now loads Git 2.45.1, pins the pre-filter baseline, limits threads to
the allocation, and writes a separate output directory per job. The prior job failed because
Sherlock's default Git did not support `worktree`. Its measured peak memory was about 7 GB;
the successful retry used 4 CPUs, 16 GB and a 90-minute limit.

## Regenerated visualization fixture

The old fixture contained 362 rows and 24 targets, without E-values. The regenerated exact
search has 331 rows, 25 targets, and `run_step` E-values throughout. It uses hp_lehninger2,
k = 12, no extension, and `--max-evalue inf`. This refresh includes earlier changes to region
finding; the difference is not caused solely by changing the reporting filter.

The three leading targets are now RTN3, BNIP2 and FBX10. The ranking tests use each target's
lowest E-value. The report integration test exercises the built `pair` command and verifies
the rendered report. Exact searches no longer show an empty bits column.

![BOK runs in the old and regenerated fixtures](images/fixture_bok_run_update.png)

Peak coverage at CED-9 residue 174 changes from 12 to 13 targets. The current BOK alignment
joins two overlapping 12-residue runs into one 13-residue run. Coverage counts runs longer
than k = 12, so BOK now contributes. An independent count of distinct targets at each residue
confirmed both peaks. The first three coverage counts and the maximum identical-residue
coverage remain unchanged. BAD is the additional target in the new fixture.

## Checks

- Rust build succeeds; the binary reports `kmerseek 0.6.0`.
- Rust tests: 431 library tests passed, 4 figure-generation tests ignored; 4 binary tests
  and 9 documentation tests passed. Tests ran with two threads.
- Python: 116 passed, including the report integration test against the built binary
  and profiling percentile boundaries, empty input, boundary ties, and stable hit ordering.
- `cargo fmt --check` and `cargo clippy --all-targets --no-default-features -- -D warnings` pass.
- Shell syntax, diff whitespace, and duplicate top-level Python definitions checked.
- Full CI now runs for pull requests targeting feature branches as well as `main`.

The [release image verification](release-0.6.0-image.md) records the post-merge build,
published digest, and completed real-data container test.

## Comparing released E-values

[The 0.5.0 versus 0.6.0 comparison](evalues-0.5.0-vs-0.6.0.md) shows identical real and shuffled inputs, the DSPP decoy, and how SEG differs from the encoded homopolymer filter.
