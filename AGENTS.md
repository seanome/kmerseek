# kmerseek Project Instructions

## Skills
`.agents/skills/` holds the review and writing rules for this repo: small PRs, Rust review,
the "are you sure?" pass before calling work done, plain writing, and figures. Read the
matching `SKILL.md` before opening a PR, reviewing Rust, or drawing a figure. The table in
`.agents/skills/README.md` says which skill covers what.

## Pull request descriptions

Start every description from `.github/pull_request_template.md`; a pull request opened through
the API does not get it by itself. `Why this PR (Olga)` and `What I learned (Olga)` are always
the first two headings, above the diagram, and only the "Written by ..." note goes above them.
Olga writes both: when you edit a description, keep her words (added 2027-01-02).

## Required review and fix rounds

Added 2026-12-17 at Olga's request: always use the review for the code being changed.

- Rust code: run `rustacean-review`, fix confirmed findings, run a fresh independent
  `rustacean-review` of the whole target, then fix the second round's confirmed findings.
- Analysis code: use the same two-round sequence with `analysis-review`.
- For mixed changes, apply both reviews to their respective code. Use `review-fix-review`
  to track the two rounds, tests, fixes and findings that were rejected with evidence.
- Do not give the second reviewer the first round's findings or fixes. Report if a fix
  made after round two has not received another review; do not start a third round by default.
- A delegated reviewer performs its assigned single round; the coordinating agent owns
  the full sequence and the PR report.

## Project Overview
Rust protein k-mer search tool using HP/Dayhoff/protein encodings and MinHash sketches.
- Key files: `src/rust/index.rs`, `src/rust/search.rs`, `src/rust/main.rs`, `Cargo.toml`
- Branch: `olgabot/rust-search`

## Architecture
- `ProteomeIndex`: RocksDB-backed index; stores signatures in chunks + individual `sig_{md5}` entries + `search_cache`
- `ProteinSearcher`: wraps ProteomeIndex + SearchStats + target_list + inverted_index for search
- `search_one()`: streaming search path used in main.rs (one query at a time)
- `ProteinSketch`: full signature with kmer_infos needed for `find_matched_regions()`

## Performance Optimizations Implemented
1. **Inverted index** (`HashMap<u64, Vec<u32>>`): reduces O(Q×T) to O(Q×candidates)
2. **Search cache** saved at index time: `target_list`, `inverted_index`, `kmer_frequencies`
3. **Individual signature storage** (`sig_{md5}` RocksDB keys): on-demand loading at search time
4. **Fast search startup** via `ProteomeIndex::open_for_search()`: reads only metadata, no signatures loaded
5. **`sig_cache: DashMap`** in `ProteinSearcher`: lazy cache avoids repeated RocksDB reads for hot targets
6. **Batch parallel query processing** in main.rs: `BATCH_SIZE=500` queries processed via `par_iter()` at the outer loop
7. **`search()` and `search_all_vs_all()`** updated to use inverted index via `search_one()` instead of O(N²) exhaustive search
8. **PreparedQuery.mins** used directly in `compare()` instead of recomputing
9. **`calculate_similarity_from_precomputed()`**: avoids double intersection computation
10. **Sequential iter** (not par_iter) for small collections (intersection stats)

## Key API
- `ProteomeIndex::open_for_search(path)`: minimal open (no signature loading)
- `ProteomeIndex::load_search_cache()`: returns `(target_list, inverted_index, kmer_frequencies)`
- `ProteomeIndex::get_signature_by_md5(md5)`: on-demand signature loading from RocksDB
- `ProteomeIndex::save_inverted_index()`: private; called by `save_state()`
- `ProteinSearcher::load(path)`: fast path (uses cache) or slow path (loads all signatures)

## RocksDB Notes
- No column families currently (flat key namespace)
- Individual signature keys: `sig_{md5}` → serialized `ProteinSketchStore`
- Metadata: `index_metadata` key → `ProteomeIndexMetadata`
- Search cache: `search_cache` key → `SearchCache` (target_list + inverted_index + kmer_frequencies)
- Chunk format (backward compat): `signatures_chunk_{n}` keys

## Testing
- All tests, in this order (the command-line tests run the program the first line builds):
  1. `cargo build --no-default-features --bins --examples --benches`
  2. `cargo test --no-default-features --lib --bins -- --test-threads=2`
  3. `cargo test --doc --no-default-features`
- Single test: `cargo test --no-default-features --lib search::tests::test_search_database_bcl2_ced9`
- With default threads, occasional SIGABRT from RocksDB lock contention in parallel tests (pre-existing, not a bug in our code)
- `test_cli_search_bcl2_ced9` now checks for "Total matches" (was "Found") in stderr