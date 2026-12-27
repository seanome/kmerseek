use assert_cmd::prelude::*;
use predicates::prelude::*;
use std::process::Command;
use tempfile::tempdir;

use approx::assert_relative_eq;
use rstest::rstest;

use crate::alphabets::Alphabet;
use crate::search::SearchResultCsv;
use crate::tests::test_fixtures::{TEST_BLC2_FASTA, TEST_CED9_FASTA, TEST_FASTA_GZ};

/// The `kmerseek` binary that `cargo build` wrote, as a command ready for arguments.
///
/// `assert_cmd` finds the binary from the test executable's own path, which works while
/// test executables sit next to it in `target/<profile>/deps/`. From Rust 1.100 Cargo keeps
/// test executables under `target/<profile>/build/kmerseek/<hash>/out/`, so that guess
/// points at a folder with no binary in it, and every test here failed with a
/// `NotFoundError`. When the guess does not exist this falls back to
/// `target/<profile>/kmerseek` (or under `CARGO_TARGET_DIR` when that is set), which is
/// where Cargo still puts the binary.
fn kmerseek() -> Command {
    let guess = assert_cmd::cargo::cargo_bin("kmerseek");
    if guess.exists() {
        return Command::new(guess);
    }
    let target = std::env::var_os("CARGO_TARGET_DIR")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("target"));
    let profile = if cfg!(debug_assertions) { "debug" } else { "release" };
    Command::new(target.join(profile).join(format!("kmerseek{}", std::env::consts::EXE_SUFFIX)))
}

/// Rows `kmerseek search` writes for CED9 against the 25-protein fixture at hp k=12, exact
/// runs, `--max-evalue 10` (the default) and every other filter open. Of the 25 fixture
/// proteins, 8 have a region at E <= 10 (`CED9_TARGETS_HP_K12_MAX_EVALUE_10`), and their
/// regions make 147 rows. With `--max-evalue inf` all 25 pass and write 331 rows
/// (`test_cli_search_writes_no_inf`).
const CED9_ROWS_HP_K12_MAX_EVALUE_10: usize = 147;

/// Targets in `CED9_ROWS_HP_K12_MAX_EVALUE_10`, lowest E-value first: RTN3 0.14, BNIP2 0.46,
/// FBX10 0.55, BAK 1.8, B2CL1 4.0, BCL2 4.5, B2L14 7.2 and B2L13 7.8. Read off a
/// `--max-evalue inf` search of the same fixture; the next is XIAP at 14.4.
const CED9_TARGETS_HP_K12_MAX_EVALUE_10: usize = 8;

/// The same search with the default seed extension, against an index that holds a fit.
/// Extended regions get Karlin-Altschul E-values from the index's fit, so more targets pass
/// E <= 10 than in the exact search.
const CED9_ROWS_HP_K12_MAX_EVALUE_10_EXTENDED: usize = 244;

#[test]
fn test_cli_help() -> Result<(), Box<dyn std::error::Error>> {
    let mut cmd = kmerseek();
    cmd.arg("--help");
    cmd.assert().success().stdout(predicate::str::contains(
        "Efficient protein domain annotation search with reduced amino acid k-mers",
    ));

    Ok(())
}

#[test]
fn test_cli_index_help() -> Result<(), Box<dyn std::error::Error>> {
    let mut cmd = kmerseek();
    cmd.args(["index", "--help"]);
    cmd.assert().success().stdout(predicate::str::contains("Index a FASTA file"));

    Ok(())
}

#[test]
fn test_cli_index_basic() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let output_path = temp_dir.path().join("test_output.db");

    let mut cmd = kmerseek();
    cmd.args([
        "index",
        "--input",
        "tests/testdata/fasta/ced9.fasta",
        "--output",
        output_path.to_str().unwrap(),
        "--ksize",
        "5",
        "--alphabet",
        "protein20",
    ]);

    cmd.assert().success().stderr(predicate::str::contains("Indexing completed successfully!"));

    // Check that the output database was created
    assert!(output_path.exists());

    Ok(())
}

#[test]
fn test_cli_index_gzipped() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let output_path = temp_dir.path().join("test_output_gz.db");

    let mut cmd = kmerseek();
    cmd.args([
        "index",
        "--input",
        TEST_FASTA_GZ,
        "--output",
        output_path.to_str().unwrap(),
        "--ksize",
        "10",
        "--alphabet",
        "hp_lehninger2",
    ]);

    cmd.assert().success().stderr(predicate::str::contains("Indexing completed successfully!"));

    // Check that the output database was created
    assert!(output_path.exists());

    Ok(())
}

#[test]
fn test_cli_index_every_alphabet() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;

    // Every alphabet, not a sample: a wrong table or hash function shows up as an indexing
    // failure. Built from `Alphabet::all()`, so a newly added alphabet is indexed here
    // without editing the list. The count is pinned so that dropping an alphabet from
    // `Alphabet::all()` fails here; raise it when adding one.
    let alphabets: Vec<&str> = Alphabet::all().iter().map(Alphabet::to_moltype).collect();
    assert_eq!(alphabets.len(), 24, "every alphabet must be exercised here");

    for alphabet in &alphabets {
        let output_path = temp_dir.path().join(format!("test_output_{}.db", alphabet));

        let mut cmd = kmerseek();
        cmd.args([
            "index",
            "--input",
            TEST_CED9_FASTA,
            "--output",
            output_path.to_str().unwrap(),
            "--ksize",
            "8",
            "--alphabet",
            alphabet,
        ]);

        cmd.assert().success().stderr(predicate::str::contains("Indexing completed successfully!"));

        // Check that the output database was created
        assert!(output_path.exists());

        // Search the database just built, so an alphabet that indexes but is missing from
        // the detected-alphabet match in main.rs fails here.
        let results_path = temp_dir.path().join(format!("test_results_{}.csv", alphabet));
        let mut search_cmd = kmerseek();
        search_cmd.args([
            "search",
            "--query",
            TEST_CED9_FASTA,
            "--target",
            output_path.to_str().unwrap(),
            "--output",
            results_path.to_str().unwrap(),
            "--ksize",
            "8",
            "--alphabet",
            alphabet,
            "--min-shared-kmers",
            "0",
            "--max-evalue",
            "inf",
        ]);
        // The database holds only Ced9, the query itself, and a search always skips a
        // query's identical entry, so there are no result rows to check. Success, with the
        // query read, shows the stored alphabet was recognized.
        search_cmd.assert().success().stderr(predicate::str::contains("Total queries: 1"));
        assert!(results_path.exists(), "no results file for {}", alphabet);
    }

    Ok(())
}

/// `--ksize 0` used to abort with an integer-underflow panic partway through
/// indexing. It should fail cleanly, with a message naming the problem.
#[test]
fn test_cli_index_rejects_zero_ksize() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let output_path = temp_dir.path().join("zero_ksize.db");

    let mut cmd = kmerseek();
    cmd.args([
        "index",
        "--input",
        TEST_CED9_FASTA,
        "--output",
        output_path.to_str().unwrap(),
        "--ksize",
        "0",
        "--alphabet",
        "hp_lehninger2",
    ]);

    cmd.assert()
        .failure()
        .stderr(predicate::str::contains("K-mer size must be greater than 0"))
        .stderr(predicate::str::contains("panicked").not());
    assert!(!output_path.exists(), "a rejected k-mer size should leave no database behind");

    Ok(())
}

/// Low-complexity removal must round-trip: `index --remove-low-complexity`
/// persists the setting, and `search` picks it up from the index without the
/// user restating it. A mismatch would silently skew containment, so this
/// asserts on the reported value rather than just on exit status.
#[test]
fn test_cli_remove_low_complexity_round_trips_to_search() -> Result<(), Box<dyn std::error::Error>>
{
    let temp_dir = tempdir()?;

    for (flag, expected) in [(true, "true"), (false, "false")] {
        let index_path = temp_dir.path().join(format!("lc_{}.db", flag));

        let mut index_cmd = kmerseek();
        index_cmd.args([
            "index",
            "--input",
            TEST_FASTA_GZ,
            "--output",
            index_path.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp_lehninger2",
        ]);
        if flag {
            index_cmd.arg("--remove-low-complexity");
        }
        index_cmd
            .assert()
            .success()
            .stderr(predicate::str::contains("Indexing completed successfully!"));

        // Search must recover the setting from the index, with no flag passed here.
        let mut search_cmd = kmerseek();
        search_cmd.args([
            "search",
            "--query",
            TEST_CED9_FASTA,
            "--target",
            index_path.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp_lehninger2",
        ]);
        let state = if expected == "true" { "REMOVED" } else { "KEPT" };
        search_cmd
            .assert()
            .success()
            .stderr(predicate::str::contains(format!(
                "Index: low-complexity k-mers were {state} when it was built"
            )))
            .stderr(predicate::str::contains(format!(
                "This search: low-complexity k-mers are {state} from query sketches"
            )))
            .stderr(predicate::str::contains("(matching the index)"))
            // Agreeing with the index must not warn.
            .stderr(predicate::str::contains("WARNING").not());
    }

    Ok(())
}

/// Overriding the index's setting at search time is allowed but warned about,
/// because containment is only comparable when both sides drop the same k-mers.
#[test]
fn test_cli_search_remove_low_complexity_override_warns() -> Result<(), Box<dyn std::error::Error>>
{
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("kept.db");

    let mut index_cmd = kmerseek();
    index_cmd.args([
        "index",
        "--input",
        TEST_FASTA_GZ,
        "--output",
        index_path.to_str().unwrap(),
        "--ksize",
        "12",
        "--alphabet",
        "hp_lehninger2",
    ]);
    index_cmd.assert().success();

    let mut search_cmd = kmerseek();
    search_cmd.args([
        "search",
        "--query",
        TEST_CED9_FASTA,
        "--target",
        index_path.to_str().unwrap(),
        "--ksize",
        "12",
        "--alphabet",
        "hp_lehninger2",
        "--remove-low-complexity",
    ]);

    search_cmd
        .assert()
        .success()
        .stderr(predicate::str::contains("Index: low-complexity k-mers were KEPT"))
        .stderr(predicate::str::contains(
            "This search: low-complexity k-mers are REMOVED from query sketches",
        ))
        .stderr(predicate::str::contains("WARNING: this disagrees with the index"));

    Ok(())
}

/// The results file records the setting per row, so a CSV is self-describing
/// without needing the command line that produced it.
#[test]
fn test_cli_search_csv_records_remove_low_complexity() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;

    for (flag, expected) in [(true, "true"), (false, "false")] {
        let index_path = temp_dir.path().join(format!("csv_{flag}.db"));
        let csv_path = temp_dir.path().join(format!("csv_{flag}.csv"));

        let mut index_cmd = kmerseek();
        index_cmd.args([
            "index",
            "--input",
            TEST_FASTA_GZ,
            "--output",
            index_path.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp_lehninger2",
        ]);
        if flag {
            index_cmd.arg("--remove-low-complexity");
        }
        index_cmd.assert().success();

        let mut search_cmd = kmerseek();
        search_cmd.args([
            "search",
            // Exact runs: the index holds a Karlin-Altschul fit, so an omitted penalty
            // would extend.
            "--extend-mismatch-penalty",
            "0",
            "--query",
            TEST_CED9_FASTA,
            "--target",
            index_path.to_str().unwrap(),
            "--output",
            csv_path.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp_lehninger2",
            // Every pair, so the count below depends on the regions, not on the E-value cut.
            "--max-evalue",
            "inf",
        ]);
        search_cmd.assert().success();

        // Parsed with a real CSV reader, not split(','): some FASTA descriptions
        // hold a comma, so the writer quotes those fields and a naive split
        // shifts every column after them.
        let mut reader = csv::Reader::from_path(&csv_path)?;
        let header = reader.headers()?.clone();
        let col = header
            .iter()
            .position(|h| h == "remove_low_complexity")
            .expect("remove_low_complexity column");
        // It sits with the other run metadata rather than at the end.
        assert_eq!(&header[col - 1], "moltype");

        let mut rows = 0;
        for record in reader.records() {
            assert_eq!(&record?[col], expected);
            rows += 1;
        }
        // 330 regions: chaining seeds per diagonal merges the pieces a repeated k-mer used to
        // split (362 before).
        assert_eq!(rows, 330, "ced9 against the 25-sequence bcl2 index at k=12");
    }

    Ok(())
}

/// Auto-generated names must differ with and without removal, and for every
/// `--pr-same-from`, or indexing the same FASTA both ways would find the first database in
/// the way. Every name carries its rule, the default `region-length-scaled` included, so
/// none is the name kmerseek 0.5.1 gave a `region` index
/// (`ced9.fasta.hp_lehninger2.k8.scaled1.kmerseek.rocksdb`).
/// `kmerseek index` refuses an output that already holds something.
#[test]
fn test_cli_remove_low_complexity_auto_filename_does_not_collide(
) -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let fasta = temp_dir.path().join("ced9.fasta");
    std::fs::copy(TEST_CED9_FASTA, &fasta)?;
    let index = |extra: &[&str]| {
        kmerseek()
            .args(["index", "--input", fasta.to_str().unwrap()])
            .args(["--ksize", "8", "--alphabet", "hp_lehninger2"])
            .args(extra)
            .assert()
    };
    index(&[]).success();
    index(&["--remove-low-complexity"]).success();
    index(&["--pr-same-from", "region-scaled"]).success();
    index(&["--pr-same-from", "pair"]).success();
    index(&["--pr-same-from", "region"]).success();

    // `--alphabet hp_lehninger2` is stored under that name, so that is what the
    // generated filename carries. The names below are every entry the five builds made.
    let stem = "ced9.fasta.hp_lehninger2.k8.scaled1";
    let mut made: Vec<String> = std::fs::read_dir(temp_dir.path())?
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name != "ced9.fasta")
        .collect();
    made.sort();
    // In byte order, the order `made` is sorted in: `-` sorts before `.`.
    let expected: Vec<String> = [
        ".nolowcomplexity.pr-same-from-region-length-scaled",
        ".pr-same-from-pair",
        ".pr-same-from-region-length-scaled",
        ".pr-same-from-region-scaled",
        ".pr-same-from-region",
    ]
    .iter()
    .map(|segments| format!("{stem}{segments}.kmerseek.rocksdb"))
    .collect();
    assert_eq!(made, expected);
    // The build with no flags: the default rule, region-length-scaled.
    let kept_all = temp_dir.path().join(&expected[2]);

    // The same build again finds the first index in its way and stops before writing.
    index(&[]).failure().stderr(predicate::str::contains(format!(
        "{} already exists. `kmerseek index` writes a new index",
        kept_all.display()
    )));
    Ok(())
}

#[test]
fn test_cli_index_nonexistent_file() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let output_path = temp_dir.path().join("test_error.db");

    let mut cmd = kmerseek();
    cmd.args([
        "index",
        "--input",
        "nonexistent.fasta",
        "--output",
        output_path.to_str().unwrap(),
        "--ksize",
        "5",
    ]);

    // WHY: The index command now validates file existence and returns a clear, custom
    // error message instead of the lower-level OS error. We assert on the stable,
    // human-friendly prefix ("FASTA file not found") rather than the exact OS string
    // ("No such file or directory"), which can vary across platforms.
    cmd.assert().failure().stderr(predicate::str::contains("FASTA file not found"));

    Ok(())
}

#[test]
fn test_cli_index_missing_required_args() -> Result<(), Box<dyn std::error::Error>> {
    let mut cmd = kmerseek();
    cmd.args(["index", "--ksize", "5"]);

    cmd.assert().failure().stderr(predicate::str::contains("required"));

    Ok(())
}

/// Indexes bcl2_first25 at k = 12 in hp_lehninger2 with `--ka-queries n` and searches CED9
/// against it with `search_args` added, returning the search's stderr.
fn search_stderr_with_ka_queries(
    ka_queries: &str,
    search_args: &[&str],
) -> Result<String, Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    let index_path = index_path.to_str().unwrap();
    let common = ["--ksize", "12", "--alphabet", "hp_lehninger2"];
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(common)
        .args(["--ka-queries", ka_queries])
        .assert()
        .success();
    let output_csv = temp_dir.path().join("hits.csv");
    let search = kmerseek()
        .args(["search", "--query", TEST_CED9_FASTA, "--target", index_path])
        .args(["--output", output_csv.to_str().unwrap()])
        .args(common)
        .args(search_args)
        .assert()
        .success();
    Ok(String::from_utf8(search.get_output().stderr.clone())?)
}

/// A bad extension flag stops the search with the reason: a negative, NaN or infinite
/// mismatch penalty, a NaN give-up margin, or a non-positive `--ka-k` (even with extension
/// off).
#[test]
fn test_cli_search_rejects_a_bad_extension_flag() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    let index_path = index_path.to_str().unwrap();
    let common = ["--ksize", "12", "--alphabet", "hp_lehninger2"];
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(common)
        .args(["--ka-queries", "0"])
        .assert()
        .success();
    let cases: [(&[&str], &str); 6] = [
        (&["--extend-mismatch-penalty=-2"], "--extend-mismatch-penalty must be above 0 (got -2)"),
        (&["--extend-mismatch-penalty", "nan"], "--extend-mismatch-penalty must be above 0"),
        // `--ka-k` is checked even when extension is off.
        (
            &["--extend-mismatch-penalty", "0", "--ka-k=-1"],
            "--ka-k must be positive and finite (got -1)",
        ),
        (
            &["--extend-mismatch-penalty", "inf"],
            "--extend-mismatch-penalty must be above 0 (got inf)",
        ),
        (&["--extend-xdrop", "nan"], "--extend-xdrop must be 0 or more (got NaN)"),
        (
            &["--extend-mismatch-penalty", "2", "--extend-xdrop", "nan"],
            "--extend-xdrop must be 0 or more (got NaN)",
        ),
    ];
    for (args, message) in cases {
        kmerseek()
            .args(["search", "--query", TEST_CED9_FASTA, "--target", index_path])
            .args(["--output", temp_dir.path().join("hits.csv").to_str().unwrap()])
            .args(common)
            .args(args)
            .assert()
            .failure()
            .stderr(predicate::str::contains(message));
    }
    // The flags are checked before the target is opened: with a target that does not exist,
    // the flag message is still the one reported, not an open error.
    kmerseek()
        .args(["search", "--query", TEST_CED9_FASTA])
        .args(["--target", temp_dir.path().join("missing.db").to_str().unwrap()])
        .args(["--output", temp_dir.path().join("hits.csv").to_str().unwrap()])
        .args(common)
        .args(["--extend-mismatch-penalty=-2"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("--extend-mismatch-penalty must be above 0 (got -2)"));
    Ok(())
}

/// Without `--extend-mismatch-penalty`, a search against an index that holds a
/// Karlin-Altschul fit extends with the penalty and give-up margin the fit was made for
/// (the index defaults, 2 and 8) and takes r_database and K from it, fitting nothing.
#[test]
fn test_cli_search_extends_by_default_with_the_index_fit() -> Result<(), Box<dyn std::error::Error>>
{
    let stderr = search_stderr_with_ka_queries("200", &[])?;
    assert!(
        stderr
            .contains("Seed extension: mismatch penalty 2, give-up margin 8, chain gap 0 shift 0"),
        "{stderr}"
    );
    assert!(stderr.contains("(stored in the index: "), "{stderr}");
    // A give-up margin the index has no fit for still extends, at penalty 2, and fits K now.
    let stderr = search_stderr_with_ka_queries("200", &["--extend-xdrop", "12"])?;
    assert!(
        stderr
            .contains("Seed extension: mismatch penalty 2, give-up margin 12, chain gap 0 shift 0"),
        "{stderr}"
    );
    assert!(stderr.contains("(fitted now: "), "{stderr}");
    Ok(())
}

/// `--extend-mismatch-penalty 0` keeps regions exact against an index with a fit, and an
/// index built with `--ka-queries 0` holds no fit, so an omitted penalty keeps them exact
/// and a note says so. Neither search uses a K (no `Karlin-Altschul:` line).
#[test]
fn test_cli_search_exact_with_penalty_zero_or_no_index_fit(
) -> Result<(), Box<dyn std::error::Error>> {
    let off = "Seed extension: off (regions are exact runs)";
    let note =
        "NOTE: the index holds no Karlin-Altschul fit for --pr-same-from region-length-scaled";
    let stderr = search_stderr_with_ka_queries("200", &["--extend-mismatch-penalty", "0"])?;
    assert!(stderr.contains(off), "{stderr}");
    assert!(!stderr.contains(note), "{stderr}");
    let stderr = search_stderr_with_ka_queries("0", &[])?;
    assert!(stderr.contains(off), "{stderr}");
    assert!(stderr.contains(note), "{stderr}");
    assert!(!stderr.contains("Karlin-Altschul:"), "{stderr}");
    Ok(())
}

#[test]
fn test_cli_search_bcl2_ced9() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;

    // Step 1: Create target index from bcl2_first25 FASTA
    let target_index_path = temp_dir.path().join("target_index.db");
    let mut index_cmd = kmerseek();
    index_cmd.args([
        "index",
        "--input",
        TEST_FASTA_GZ,
        "--output",
        target_index_path.to_str().unwrap(),
        "--ksize",
        "12",
        "--alphabet",
        "hp_lehninger2",
    ]);

    index_cmd
        .assert()
        .success()
        .stderr(predicate::str::contains("Indexing completed successfully!"));
    assert!(target_index_path.exists(), "Target index should be created");

    // Step 2: Run search with CED9 as query
    let output_csv = temp_dir.path().join("search_results.csv");
    let mut search_cmd = kmerseek();
    // WHY: This test validates known ground-truth values for the BCL2/CED9 match (see
    // n_intersecting_hashes/containment/etc. assertions below), at the default E-value cut
    // spelled out: BCL2's lowest region E-value is 4.45, so it passes E <= 10.
    search_cmd.args([
        "search",
        // Exact runs: the index holds a Karlin-Altschul fit, so an omitted penalty
        // would extend.
        "--extend-mismatch-penalty",
        "0",
        "--query",
        TEST_CED9_FASTA,
        "--target",
        target_index_path.to_str().unwrap(),
        "--output",
        output_csv.to_str().unwrap(),
        "--ksize",
        "12",
        "--alphabet",
        "hp_lehninger2",
        "--min-shared-kmers",
        "0",
        "--max-evalue",
        "10",
    ]);

    search_cmd.assert().success().stderr(predicate::str::contains("Total matches"));

    // Step 3: Verify output CSV exists and contains expected results
    assert!(output_csv.exists(), "Search results CSV should be created");

    // Verify CSV file is not empty
    let csv_content = std::fs::read_to_string(&output_csv)?;
    assert!(!csv_content.is_empty(), "CSV file should not be empty");
    // One line per row plus the header (see CED9_ROWS_HP_K12_MAX_EVALUE_10).
    assert_eq!(csv_content.lines().count(), CED9_ROWS_HP_K12_MAX_EVALUE_10 + 1);

    // Read and verify CSV contents
    // WHY: We deserialize into SearchResultCsv which is the same struct used for CSV output.
    // This ensures type safety and matches exactly what the CLI writes to the CSV file.
    // Each matched region gets its own row, so we may have multiple rows per SearchResult.
    let mut reader = csv::Reader::from_path(&output_csv)?;
    let mut results_count = 0;
    let mut found_bcl2 = false;
    let mut targets = std::collections::BTreeSet::new();

    for result in reader.deserialize::<SearchResultCsv>() {
        let record = match result {
            Ok(r) => r,
            Err(e) => {
                eprintln!("CSV deserialization error: {}", e);
                eprintln!(
                    "CSV file content (first 500 chars): {}",
                    &csv_content[..csv_content.len().min(500)]
                );
                return Err(Box::new(e));
            }
        };
        results_count += 1;
        targets.insert(record.target_name.clone());

        // Check if we found BCL2_HUMAN in the results
        if record.target_name.contains("BCL2_HUMAN") {
            found_bcl2 = true;

            // Verify query name contains CED9
            assert!(
                record.query_name.contains("CED9_CAEEL"),
                "Query name should contain CED9_CAEEL, got {}",
                record.query_name
            );

            // Verify ksize, scaled, and moltype match
            assert_eq!(record.ksize, 12, "Ksize should be 12");
            assert_eq!(record.scaled, 1, "Scaled should be 1");
            assert_eq!(
                record.moltype, "hp_lehninger2",
                "Moltype should be the normalized name for the hp alphabet"
            );

            // Verify we have intersecting k-mers
            // WHY: These values come from the compare test in search.rs (BCL2_CED9_K12 constant),
            // which uses sourmash sig overlap to get ground truth values for k=12, scaled=1, hp encoding.
            assert_eq!(
                record.n_intersecting_hashes, 24,
                "Should have 24 intersecting k-mers between CED9 and BCL2, got {}",
                record.n_intersecting_hashes
            );

            // Verify similarity metrics match expected values from compare test
            assert_relative_eq!(record.containment, 0.09091, epsilon = 1e-5);
            assert_relative_eq!(record.jaccard, 0.05217, epsilon = 1e-5);
            assert_relative_eq!(record.max_containment, 0.10909, epsilon = 1e-5);
            assert_relative_eq!(record.containment_target_in_query, 0.10909, epsilon = 1e-5);

            // Verify TF-IDF is meaningful (should not be 0 with multiple signatures)
            assert_relative_eq!(record.query_tfidf, 565.119680433367, epsilon = 1e-5);
            // Folddisco-style coverage score: IDF sum over the 24 shared k-mers times
            // 239^-0.5 (BCL2_HUMAN's length). Same value as the compare test in search.rs.
            assert_relative_eq!(record.coverage_score, 2.361544022707993, epsilon = 1e-5);
        }
    }

    assert_eq!(results_count, CED9_ROWS_HP_K12_MAX_EVALUE_10);
    assert_eq!(targets.len(), CED9_TARGETS_HP_K12_MAX_EVALUE_10, "{targets:?}");

    // Verify we found BCL2_HUMAN in the results
    assert!(found_bcl2, "Should find a match with BCL2_HUMAN in the search results");

    Ok(())
}

/// Searching the same index twice writes the same bytes. Candidates are compared in parallel
/// over a HashSet, so without `sort_results` the rows came out in a new order each run, and
/// sums over shared k-mers changed in the last digit.
#[test]
fn test_cli_search_output_is_reproducible() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    let index_path = index_path.to_str().unwrap();
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(["--ksize", "12", "--alphabet", "hp_lehninger2"])
        .assert()
        .success();

    let search = |name: &str| -> Result<String, Box<dyn std::error::Error>> {
        let csv = temp_dir.path().join(name);
        kmerseek()
            .args(["search", "--query", TEST_CED9_FASTA, "--target", index_path])
            .args(["--output", csv.to_str().unwrap()])
            .args(["--ksize", "12", "--alphabet", "hp_lehninger2"])
            .args(["--min-shared-kmers", "0", "--max-evalue", "10"])
            .assert()
            .success();
        Ok(std::fs::read_to_string(csv)?)
    };
    let first = search("run1.csv")?;
    let second = search("run2.csv")?;

    // Header plus one line per row. The index holds a fit, so the search extends by default
    // (CED9_ROWS_HP_K12_MAX_EVALUE_10_EXTENDED).
    assert_eq!(first.lines().count(), CED9_ROWS_HP_K12_MAX_EVALUE_10_EXTENDED + 1);
    assert_eq!(first, second);
    Ok(())
}

/// Index the 25-sequence test FASTA at `ksize`/`scaled` in `hp_lehninger2`, search CED9
/// against it with every result filter open, and return the rows hitting BCL2_HUMAN sorted
/// by query start. `scaled` is read back from the database, so `search` takes no flag.
fn index_and_search_bcl2(
    ksize: u32,
    scaled: u32,
) -> Result<Vec<SearchResultCsv>, Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let target_index_path = temp_dir.path().join("target.db");
    kmerseek()
        .args([
            "index",
            "--input",
            TEST_FASTA_GZ,
            "--output",
            target_index_path.to_str().unwrap(),
            "--ksize",
            &ksize.to_string(),
            "--scaled",
            &scaled.to_string(),
            "--alphabet",
            "hp_lehninger2",
        ])
        .assert()
        .success()
        .stderr(predicate::str::contains(format!("Scaled: {scaled}")));

    let output_csv = temp_dir.path().join("hits.csv");
    kmerseek()
        .args([
            "search",
            // Exact runs: the index holds a Karlin-Altschul fit, so an omitted penalty
            // would extend.
            "--extend-mismatch-penalty",
            "0",
            "--query",
            TEST_CED9_FASTA,
            "--target",
            target_index_path.to_str().unwrap(),
            "--output",
            output_csv.to_str().unwrap(),
            "--ksize",
            &ksize.to_string(),
            "--alphabet",
            "hp_lehninger2",
            "--min-shared-kmers",
            "0",
            "--max-evalue",
            "inf",
        ])
        .assert()
        .success()
        .stderr(predicate::str::contains(format!("Scaled: {scaled} (detected: {scaled})")));

    let mut rows = Vec::new();
    for record in csv::Reader::from_path(&output_csv)?.deserialize::<SearchResultCsv>() {
        let record = record?;
        assert_eq!(record.scaled, scaled);
        if record.target_name.contains("BCL2_HUMAN") {
            rows.push(record);
        }
    }
    rows.sort_by_key(|r| (r.region_start, r.target_start));
    Ok(rows)
}

/// `--scaled 5` keeps about a fifth of the k-mers. The same CED9 vs BCL2 search then reports
/// exactly the four regions the unit tests fix for this pair at scaled=5 (see
/// `test_sampled_regions_scaled_5_exact`), each spanning the whole exact match, with
/// `region_n_shared_kmers` counting only the kept k-mers.
#[test]
fn test_cli_index_scaled_5_search_regions() -> Result<(), Box<dyn std::error::Error>> {
    let rows = index_and_search_bcl2(12, 5)?;
    let regions: Vec<_> = rows
        .iter()
        .map(|r| {
            (
                r.region_start,
                r.region_end,
                r.target_start,
                r.target_end,
                r.region_n_shared_kmers,
                r.region_subseq.as_str(),
            )
        })
        .collect();
    assert_eq!(
        regions,
        [
            (145, 159, 130, 144, 1, "FSLYQDVVRTVGNA"),
            (162, 181, 138, 157, 1, "QCPMSYGRLIGLISFGGFV"),
            (253, 266, 80, 93, 1, "MIGAGVTAGAIGI"),
            (267, 280, 200, 213, 2, "GVVVCGRMMFSLK"),
        ]
    );
    for r in &rows {
        assert_eq!(r.n_intersecting_hashes, 5);
    }
    Ok(())
}

/// The BH1 match between CED9 and BCL2, CED9 162..181 against BCL2 138..157:
///
/// ```text
/// Ced9 pr: …RTVGNAQTD QCPMSYGRLIGLISFGGFV AAKMMESVE…
/// Ced9 hp: …pphhphppp pphhphhphhhhhphhhhh hhphhpphp…
///                     |||||||||||||||||||
/// BCL2 hp: …hhphhpphh pphhphhphhhhhphhhhh phpphppph…
/// BCL2 pr: …FATVVEELF RDGVNWGRIVAFFEFGGVM CVESVNREM…
/// ```
///
/// Whenever any of its k-mers survives the cutoff the CLI reports the whole 19-residue
/// stretch, both residue strings and the encoding intact, and `region_n_shared_kmers` counts
/// the survivors: 8, 4 and 1 of its 8 k-mers at k=12, and 5, 5, 3 and 1 of its 5 at k=15.
/// At k=12 and scaled=10 all 8 hash above the cutoff and the match is missed, which is what
/// the README's survival formula predicts for a match this short at that sampling rate.
#[rstest]
#[case::k12_scaled_1(12, 1, Some(8))]
#[case::k12_scaled_2(12, 2, Some(4))]
#[case::k12_scaled_5(12, 5, Some(1))]
#[case::k12_scaled_10(12, 10, None)]
#[case::k15_scaled_1(15, 1, Some(5))]
#[case::k15_scaled_2(15, 2, Some(5))]
#[case::k15_scaled_5(15, 5, Some(3))]
#[case::k15_scaled_10(15, 10, Some(1))]
fn test_cli_landmark_region_across_scaled(
    #[case] ksize: u32,
    #[case] scaled: u32,
    #[case] n_shared: Option<u32>,
) -> Result<(), Box<dyn std::error::Error>> {
    let rows = index_and_search_bcl2(ksize, scaled)?;
    let landmark: Vec<_> =
        rows.iter().filter(|r| r.region_start == 162 && r.target_start == 138).collect();
    let Some(n_shared) = n_shared else {
        assert!(landmark.is_empty(), "k={ksize} scaled={scaled}: {landmark:?}");
        return Ok(());
    };
    assert_eq!(landmark.len(), 1, "k={ksize} scaled={scaled}");
    let r = landmark[0];
    assert_eq!(r.region_end, 181);
    assert_eq!(r.target_end, 157);
    assert_eq!(r.region_subseq, "QCPMSYGRLIGLISFGGFV");
    assert_eq!(r.target_subseq, "RDGVNWGRIVAFFEFGGVM");
    assert_eq!(r.moltype_seq, "pphhphhphhhhhphhhhh");
    assert_eq!(r.region_length, 19);
    assert_eq!(r.region_n_shared_kmers, n_shared);
    Ok(())
}

/// Two indexes are compared sketch for sketch, so `--query-is-index` refuses a query index
/// whose scaled differs from the target's instead of reaching the assertion in
/// `find_matched_regions`.
#[test]
fn test_cli_query_is_index_rejects_scaled_mismatch() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let mut dbs = Vec::new();
    for scaled in ["1", "5"] {
        let db = temp_dir.path().join(format!("scaled_{scaled}.db"));
        kmerseek()
            .args([
                "index",
                "--input",
                TEST_FASTA_GZ,
                "--output",
                db.to_str().unwrap(),
                "--ksize",
                "12",
                "--scaled",
                scaled,
                "--alphabet",
                "hp_lehninger2",
            ])
            .assert()
            .success();
        dbs.push(db);
    }
    kmerseek()
        .args([
            "search",
            "--query",
            dbs[1].to_str().unwrap(),
            "--query-is-index",
            "--target",
            dbs[0].to_str().unwrap(),
            "--output",
            temp_dir.path().join("hits.csv").to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp_lehninger2",
        ])
        .assert()
        .failure()
        .stderr(predicate::str::contains(
            "Query index (ksize=12, scaled=5, alphabet=hp_lehninger2) was not built with the \
             target's parameters (ksize=12, scaled=1, alphabet=hp_lehninger2)",
        ));
    Ok(())
}

/// A bad `--scaled` is rejected before any database is created.
#[test]
fn test_cli_index_rejects_bad_scaled() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    for (value, message) in [("0", "must be greater than 0"), ("11", "Scaled value too large")] {
        let db = temp_dir.path().join(format!("scaled_{value}.db"));
        kmerseek()
            .args([
                "index",
                "--input",
                TEST_FASTA_GZ,
                "--output",
                db.to_str().unwrap(),
                "--scaled",
                value,
            ])
            .assert()
            .failure()
            .stderr(predicate::str::contains(message));
        assert!(!db.exists(), "--scaled {value} must not leave a database behind");
    }
    Ok(())
}

#[test]
fn test_cli_pair_bcl2_ced9_writes_json() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let output = temp_dir.path().join("pair.json");
    let mut cmd = kmerseek();
    cmd.args([
        "pair",
        "--query",
        TEST_BLC2_FASTA,
        "--target",
        TEST_CED9_FASTA,
        "--ksize",
        "12",
        "--alphabet",
        "hp",
        "--output",
        output.to_str().unwrap(),
    ]);
    // 13 regions: chaining seeds per diagonal merges two pieces a repeated k-mer used to
    // split (14 before).
    cmd.assert().success().stderr(predicate::str::contains(
        "27 shared 12-mers in 13 matched regions (hp_lehninger2)",
    ));

    let report: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&output)?)?;
    assert_eq!(report["ksize"], 12);
    assert_eq!(report["moltype"], "hp_lehninger2");
    assert_eq!(
        report["query"]["name"].as_str().unwrap().split(' ').next(),
        Some("sp|P10415|BCL2_HUMAN")
    );
    assert_eq!(report["shared_kmers"].as_array().unwrap().len(), 27);
    // The longest region comes first: BH1, 19 residues.
    assert_eq!(report["regions"][0]["query_start"], 138);
    assert_eq!(report["regions"][0]["target_start"], 162);
    assert_eq!(report["regions"][0]["length"], 19);
    Ok(())
}

#[test]
fn test_cli_pair_stdout_and_named_record() -> Result<(), Box<dyn std::error::Error>> {
    let mut cmd = kmerseek();
    cmd.args([
        "pair",
        "--query",
        TEST_CED9_FASTA,
        "--query-name",
        "sp|P41958|CED9_CAEEL",
        "--target",
        TEST_BLC2_FASTA,
        "--ksize",
        "3",
    ]);
    cmd.assert()
        .success()
        .stdout(predicate::str::contains("\"moltype\": \"protein20\""))
        .stdout(predicate::str::contains("\"kmer\": \"APG\""));
    Ok(())
}

/// `--extend-mismatch-penalty` grows regions past their exact seeds and reports the
/// mismatches inside; without it every region is exact and the new column reads 0.
///
/// The BH1 match between CED9 and BCL2 (the landmark of
/// `test_cli_landmark_region_across_scaled`, here in the `hp` alphabet) is an exact
/// 19-residue run, CED9 162..181 against BCL2 138..157. With a mismatch penalty of 2 and a
/// give-up margin of 8 the walk runs both ways from the seed, +1 where the two classes agree
/// and -2 where they differ, and keeps each side up to its best running score. To the left
/// the first two classes differ, so the score starts at -4, never gets back above 0, and
/// nothing is kept. To the right the score dips to -2, climbs to +1 after 7 residues, then
/// falls 9 below that peak and the walk stops, keeping the 7. Below, `|` marks two residues
/// in the same class and `x` two in different classes; `docs/images/xdrop_walk_bcl2_ced9_bh1.png`
/// draws the same two walks.
///
/// ```text
///           left walk    seed, exact           right walk
/// Ced9 pr: …TVGNAQTD  QCPMSYGRLIGLISFGGFV  AAKMMES VELQGQ…
/// Ced9 hp: …phhphppp  pphhphhphhhhhphhhhh  hhphhpp hphhph
///           xx|xx|xx  |||||||||||||||||||  x||x||| xxxx|x
/// BCL2 hp: …hphhpphh  pphhphhphhhhhphhhhh  phpphpp phphhh
/// BCL2 pr: …ATVVEELF  RDGVNWGRIVAFFEFGGVM  CVESVNR EMSPLV…
///
/// running score, reading outward from the seed:
///   left:  -2 -4 -3 -5 -7 -6 -8 -10                 best 0, keeps 0
///   right: -2 -1  0 -2 -1  0 +1 -1 -3 -5 -7 -6 -8   best +1 after 7, keeps 7
/// ```
///
/// The region is now 26 residues with 2 mismatches, and still has the 8 shared k-mers of
/// its seed.
///
/// Its Karlin-Altschul score with `--ka-k 0.03`: S = 24 matches - 2 x 2 mismatches = 20.
/// CED9 is 143/280 hydrophobic in the Lehninger classes and BCL2_HUMAN 146/239, so the
/// chance two random positions agree is u = 0.510714 x 0.610879 + 0.489286 x 0.389121 =
/// 0.502376, and the positive root of u e^x + (1 - u) e^(-2x) = 1 is lambda = 0.474339.
/// bits = (lambda S - ln K) / ln 2 = (9.48678 + 3.50656) / 0.693147 = 18.7454, and
/// E = K m n e^(-lambda S) with m = 280 query residues and n = 9,288 (the database's
/// residues) is 0.03 x 280 x 9288 x e^(-9.48678) = 5.9176.
#[test]
fn test_cli_search_extend_mismatch_penalty() -> Result<(), Box<dyn std::error::Error>> {
    const KSIZE: u32 = 12;
    let temp_dir = tempdir()?;
    let target_index_path = temp_dir.path().join("target_index.db");
    // Every search below passes --ka-k, so the index's own fit would never be read.
    kmerseek()
        .args([
            "index",
            "--input",
            TEST_FASTA_GZ,
            "--output",
            target_index_path.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp",
            "--ka-queries",
            "0",
        ])
        .assert()
        .success();

    let run = |extra: &[&str],
               out: &std::path::Path|
     -> Result<Vec<SearchResultCsv>, Box<dyn std::error::Error>> {
        let mut cmd = kmerseek();
        cmd.args([
            "search",
            "--query",
            TEST_CED9_FASTA,
            "--target",
            target_index_path.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp",
            "--min-shared-kmers",
            "0",
            // Every pair: extension changes E-values, so a cut would compare different
            // targets before and after.
            "--max-evalue",
            "inf",
        ]);
        cmd.args(extra);
        cmd.assert().success();
        let mut reader = csv::Reader::from_path(out)?;
        Ok(reader.deserialize::<SearchResultCsv>().collect::<Result<Vec<_>, _>>()?)
    };

    let exact = run(&[], &temp_dir.path().join("exact.csv"))?;
    // pr_same from the whole proteins: the bits and E-value below are the unit test's.
    let extended = run(
        &[
            "--extend-mismatch-penalty",
            "2",
            "--extend-xdrop",
            "8",
            "--ka-k",
            "0.03",
            "--pr-same-from",
            "pair",
        ],
        &temp_dir.path().join("extended.csv"),
    )?;

    // Off: every region of every pair, all exact; the same 331 rows as the exact search in
    // test_cli_search_writes_no_inf.
    assert_eq!(exact.len(), 331);
    assert!(exact.iter().all(|r| r.region_n_mismatches == 0));
    assert!(exact.iter().all(|r| r.region_n_shared_kmers == r.region_length - KSIZE + 1));

    // On: regions only grow or merge, so there are no more rows than before, at least one
    // region now spans a mismatch, and n_shared never exceeds what the span could hold.
    assert!(!extended.is_empty());
    assert!(extended.len() <= exact.len(), "{} vs {}", extended.len(), exact.len());
    assert!(extended.iter().any(|r| r.region_n_mismatches > 0));
    for r in &extended {
        assert!(r.region_length >= KSIZE);
        assert!(r.region_n_shared_kmers <= r.region_length - KSIZE + 1);
        assert_eq!(r.region_subseq.len() as u32, r.region_length);
        assert_eq!(r.target_subseq.len() as u32, r.region_length);
    }

    // The BH1 landmark before and after extension.
    let landmark = |rows: &[SearchResultCsv]| -> SearchResultCsv {
        let found: Vec<_> = rows
            .iter()
            .filter(|r| {
                r.target_name.contains("BCL2_HUMAN")
                    && r.region_start == 162
                    && r.target_start == 138
            })
            .collect();
        assert_eq!(found.len(), 1, "{found:?}");
        found[0].clone()
    };
    let seed = landmark(&exact);
    assert_eq!((seed.region_end, seed.target_end, seed.region_length), (181, 157, 19));
    assert_eq!(seed.region_subseq, "QCPMSYGRLIGLISFGGFV");
    assert_eq!(seed.target_subseq, "RDGVNWGRIVAFFEFGGVM");
    assert_eq!(seed.moltype_seq, "pphhphhphhhhhphhhhh");
    assert_eq!((seed.region_n_shared_kmers, seed.region_n_mismatches), (8, 0));

    // A negative give-up margin is refused, not silently run.
    let mut cmd = kmerseek();
    cmd.args([
        "search",
        "--query",
        TEST_CED9_FASTA,
        "--target",
        target_index_path.to_str().unwrap(),
        "--output",
        temp_dir.path().join("bad.csv").to_str().unwrap(),
        "--extend-mismatch-penalty",
        "2",
        "--extend-xdrop=-1",
    ]);
    cmd.assert().failure().stderr(predicate::str::contains("--extend-xdrop must be 0 or more"));

    let grown = landmark(&extended);
    assert_eq!((grown.region_end, grown.target_end, grown.region_length), (188, 164, 26));
    assert_eq!(grown.region_subseq, "QCPMSYGRLIGLISFGGFVAAKMMES");
    assert_eq!(grown.target_subseq, "RDGVNWGRIVAFFEFGGVMCVESVNR");
    assert_eq!(grown.moltype_seq, "pphhphhphhhhhphhhhhphpphpp");
    assert_eq!((grown.region_n_shared_kmers, grown.region_n_mismatches), (8, 2));
    assert_eq!(grown.db_n_kmers, 8340);
    assert_relative_eq!(grown.region_ka_bits, 18.745416480655074, epsilon = 1e-9);
    assert_relative_eq!(grown.region_ka_evalue.unwrap(), 5.917_627_122_005_681_5, epsilon = 1e-9);
    // Without extension there is no score: 0 bits and an empty E-value field.
    assert_eq!((seed.region_ka_bits, seed.region_ka_evalue), (0.0, None));
    Ok(())
}

/// Without `--ka-k` and with no fit stored in the index (`kmerseek index --ka-queries 0`),
/// `kmerseek search` fits r_database and K on the target index's own sequences before
/// searching: the 25 BCL2-family proteins of the fixture at hp k=12, against a
/// shuffled-dipeptide reference. `--ka-k` overrides the fit, and `--ka-queries 0` refuses
/// to search without one rather than guess.
#[test]
fn test_cli_search_fits_ka_when_no_k_is_given() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    // The fits below were measured with Pr(same) from each region; the index stores that
    // rule and every search here uses it.
    kmerseek()
        .args([
            "index",
            "--pr-same-from",
            "region",
            "--input",
            TEST_FASTA_GZ,
            "--output",
            index_path.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp",
            "--ka-queries",
            "0",
        ])
        .assert()
        .success()
        .stderr(predicate::str::contains("Skipping the Karlin-Altschul fit (--ka-queries 0)"));

    let search =
        |extra: &[&str]| -> Result<assert_cmd::assert::Assert, Box<dyn std::error::Error>> {
            let mut cmd = kmerseek();
            cmd.args([
                "search",
                "--query",
                TEST_CED9_FASTA,
                "--target",
                index_path.to_str().unwrap(),
                "--output",
                temp_dir.path().join("out.csv").to_str().unwrap(),
            ]);
            cmd.args(extra);
            Ok(cmd.assert())
        };

    // 200 queries asked for, 25 in the index: all of them, 9838 regions, the line read
    // off x 6.5..10.5 nats below the relatives.
    search(&["--extend-mismatch-penalty", "2"])?.success().stderr(predicate::str::contains(
        "Karlin-Altschul: K 0.0098, r_database 0.844 (fitted now: 25 database queries, 9838 \
         regions; r_database 0.844 per nat of lambda S (1 = closed form holds; closed \
         form 0.481 at the database's match probability 0.500), K 0.0098, fit on x \
         6.5..10.5, rms 0.121; shuffled-dipeptide reference slope 0.860 over the same bins",
    ));
    search(&["--extend-mismatch-penalty", "2", "--ka-k", "0.03"])?.success().stderr(
        predicate::str::contains(
            "Karlin-Altschul: K 0.0300, r_database 1.000 (--ka-k, closed-form lambda)",
        ),
    );
    // A K of zero would silently print no bits and infinite E-values.
    search(&["--extend-mismatch-penalty", "2", "--ka-k", "0"])?
        .failure()
        .stderr(predicate::str::contains("--ka-k must be positive"));
    search(&["--extend-mismatch-penalty", "3", "--ka-queries", "0"])?.success().stderr(
        predicate::str::contains(
            "Karlin-Altschul: no fit (the index has none for mismatch penalty 3, give-up margin \
             8, and --ka-queries 0 forbids fitting one now); regions are extended but not \
             chained",
        ),
    );
    // A fit that is tried and fails: one query gives too few regions in the tail.
    search(&["--extend-mismatch-penalty", "3", "--ka-queries", "1", "--chain-max-gap", "20"])?
        .success()
        .stderr(predicate::str::contains(
            "Karlin-Altschul: no fit (mismatch penalty 3, give-up margin 8: 1 calibration \
             queries gave 416 regions, but fewer than 4 score bins held 30 regions each); \
             regions are extended but not chained",
        ));
    // Shuffled queries have no relatives, so no reference is searched and none is reported.
    search(&["--extend-mismatch-penalty", "3", "--ka-null", "shuffled"])?.success().stderr(
        predicate::str::contains(
            "Karlin-Altschul: K 0.1083, r_database 1.008 (fitted now: 25 shuffled queries, \
             9582 regions; r_database 1.008 per nat of lambda S (1 = closed form holds; \
             closed form 0.609 at the database's match probability 0.500), K 0.1083, fit on \
             x 7.5..11.5, counts rise above the line from x 11.5, rms 0.256)\n",
        ),
    );
    Ok(())
}

/// `kmerseek index` refuses a penalty or give-up margin that no search could use, before it
/// creates the database, with the same wording `kmerseek search` uses.
#[test]
fn test_cli_index_refuses_bad_extension_scoring() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    for (flag, message) in [
        ("--extend-xdrop=-1", "--extend-xdrop must be 0 or more (got -1)"),
        ("--extend-mismatch-penalty=0", "--extend-mismatch-penalty must be above 0 (got 0)"),
    ] {
        kmerseek()
            .args([
                "index",
                "--input",
                TEST_FASTA_GZ,
                "--output",
                index_path.to_str().unwrap(),
                "--ksize",
                "12",
                "--alphabet",
                "hp",
                flag,
            ])
            .assert()
            .failure()
            .stderr(predicate::str::contains(message));
        assert!(!index_path.exists());
    }
    Ok(())
}

/// `kmerseek index` fits r_database and K for its penalty and give-up margin and stores
/// them; `kmerseek search` reads them back, lets `--ka-k` override them, extends without a
/// Karlin-Altschul E-value for a penalty that was never fitted when `--ka-queries 0`
/// forbids fitting one now, and fits one otherwise.
#[test]
fn test_cli_ka_fit_at_index_time_is_reused() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    // The fits below were measured with Pr(same) from each region; the index stores that
    // rule and every search here uses it.
    kmerseek()
        .args([
            "index",
            "--pr-same-from",
            "region",
            "--input",
            TEST_FASTA_GZ,
            "--output",
            index_path.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp",
            "--ka-queries",
            "25",
            // The numbers below are those of the m x n count, as is a search with --ka-k.
            "--ka-area",
            "residues",
        ])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "Fitting r_database and K on 25 database sequences (mismatch penalty 2, give-up \
             margin 8); the fit stops where their counts rise above the same sequences \
             shuffled-dipeptide",
        ))
        .stderr(predicate::str::contains(
            "Closed form at the database's own match probability 0.500: K 0.1631",
        ))
        .stderr(predicate::str::contains(
            "fitted now: 25 database queries, 9838 regions; r_database 0.844 per nat of lambda S \
             (1 = closed form holds; closed form 0.481 at the database's match probability \
             0.500), K 0.0098, fit on x 6.5..10.5, rms 0.121; shuffled-dipeptide reference \
             slope 0.860 over the same bins",
        ))
        .stderr(predicate::str::contains(
            "Stored in the index for --extend-mismatch-penalty 2 --extend-xdrop 8",
        ));

    let search =
        |extra: &[&str]| -> Result<assert_cmd::assert::Assert, Box<dyn std::error::Error>> {
            let mut cmd = kmerseek();
            cmd.args([
                "search",
                "--query",
                TEST_CED9_FASTA,
                "--target",
                index_path.to_str().unwrap(),
                "--output",
                temp_dir.path().join("out.csv").to_str().unwrap(),
                // Every pair, so the region counts below do not depend on the E-value cut.
                "--max-evalue",
                "inf",
            ]);
            cmd.args(extra);
            Ok(cmd.assert())
        };

    search(&["--extend-mismatch-penalty", "2"])?.success().stderr(predicate::str::contains(
        "Karlin-Altschul: K 0.0098, r_database 0.844 (stored in the index: 25 database queries, 9838 regions",
    ));
    search(&["--extend-mismatch-penalty", "2", "--ka-k", "0.03"])?.success().stderr(
        predicate::str::contains(
            "Karlin-Altschul: K 0.0300, r_database 1.000 (--ka-k, closed-form lambda)",
        ),
    );
    search(&["--extend-mismatch-penalty", "3", "--ka-queries", "0"])?.success().stderr(
        predicate::str::contains(
            "Karlin-Altschul: no fit (the index has none for mismatch penalty 3, give-up margin \
             8, and --ka-queries 0 forbids fitting one now); regions are extended",
        ),
    );
    // Without a fit the regions are still extended, but carry no Karlin-Altschul E-value:
    // every region_evalue is the run E-value times the step factor.
    let mut reader = csv::Reader::from_path(temp_dir.path().join("out.csv"))?;
    let header = reader.headers()?.clone();
    let col = |name: &str| header.iter().position(|h| h == name).unwrap();
    let (mismatches, ka_evalue, source) =
        (col("region_n_mismatches"), col("region_ka_evalue"), col("region_evalue_source"));
    let rows: Vec<csv::StringRecord> = reader.records().collect::<Result<_, _>>()?;
    // CED-9 against the 25 proteins at hp k=12: 330 regions, 71 of them extended across at
    // least one mismatch.
    assert_eq!(rows.len(), 330);
    let extended = rows.iter().filter(|r| r[mismatches].parse::<u32>().unwrap() > 0).count();
    assert_eq!(extended, 71);
    assert!(rows.iter().all(|r| r[ka_evalue].is_empty()));
    assert!(rows.iter().all(|r| &r[source] == "run_step"));
    search(&["--extend-mismatch-penalty", "3", "--ka-queries", "25"])?.success().stderr(
        predicate::str::contains(
            "Karlin-Altschul: K 0.0505, r_database 0.916 (fitted now: 25 database queries, 9854 regions; r_database 0.916",
        ),
    );
    Ok(())
}

/// `--ka-k` with `--ka-r-database` is a whole fit given by hand. Given the numbers an
/// index stored, a search prints exactly the E-values the stored fit gives, so one index's
/// fit can be used to search another. `--ka-r-database` needs `--ka-k` and must be
/// positive.
#[test]
fn test_cli_ka_r_database_reproduces_the_stored_fit() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    let survival = temp_dir.path().join("survival.csv");
    kmerseek()
        .args([
            "index",
            "--input",
            TEST_FASTA_GZ,
            "--output",
            index_path.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp",
            "--ka-queries",
            "25",
            // The numbers below are those of the m x n count, as is a search with --ka-k.
            "--ka-area",
            "residues",
            "--ka-survival-out",
            survival.to_str().unwrap(),
        ])
        .assert()
        .success();

    // The stored fit, at full precision, from the survival curve's own columns.
    let mut reader = csv::Reader::from_path(&survival)?;
    let headers = reader.headers()?.clone();
    let column = |name: &str| headers.iter().position(|h| h == name).unwrap();
    let first = reader.records().next().expect("one row per score bin")?;
    let k = first[column("k")].to_string();
    let r_database = first[column("r_database")].to_string();
    // The rule the fit was made with, which a search given this K must count Pr(same) by:
    // the default, `region-length-scaled`, as the index was built without --pr-same-from.
    assert_eq!(&first[column("pr_same_from")], "region-length-scaled");
    // Those strings must parse back to exactly the fit the index stored, on every row.
    let stored_fit = crate::index::ProteomeIndex::open_for_search(&index_path)?
        .ka_calibration(crate::search::ExtensionScoring::new(
            crate::search::DEFAULT_MISMATCH_PENALTY,
            crate::search::DEFAULT_XDROP,
        )?)?
        .expect("the index stores a fit for C 2, X 8")
        .ka_params();
    for row in reader.records() {
        let row = row?;
        assert_eq!(&row[column("k")], k);
        assert_eq!(&row[column("r_database")], r_database);
    }
    assert_eq!(k.parse::<f64>()?, stored_fit.k);
    assert_eq!(r_database.parse::<f64>()?, stored_fit.r_database);

    let penalty = crate::search::DEFAULT_MISMATCH_PENALTY.to_string();
    let xdrop = crate::search::DEFAULT_XDROP.to_string();
    let search = |out: &std::path::Path, extra: &[&str]| {
        let mut cmd = kmerseek();
        cmd.args([
            "search",
            "--query",
            TEST_CED9_FASTA,
            "--target",
            index_path.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--extend-mismatch-penalty",
            &penalty,
            "--extend-xdrop",
            &xdrop,
        ]);
        cmd.args(extra);
        Ok::<_, Box<dyn std::error::Error>>(cmd.assert())
    };
    let evalues = |out: &std::path::Path| -> Result<Vec<String>, Box<dyn std::error::Error>> {
        let mut reader = csv::Reader::from_path(out)?;
        let i = reader.headers()?.iter().position(|h| h == "region_evalue").unwrap();
        // Rows come out in the order the parallel search finishes them, so compare the
        // E-values as a sorted list.
        let mut v: Vec<String> =
            reader.records().map(|r| r.map(|r| r[i].to_string())).collect::<Result<_, _>>()?;
        v.sort();
        Ok(v)
    };

    let stored = temp_dir.path().join("stored.csv");
    search(&stored, &[])?
        .success()
        .stderr(predicate::str::contains("(stored in the index: 25 database queries"));
    let given = temp_dir.path().join("given.csv");
    search(&given, &["--ka-k", &k, "--ka-r-database", &r_database])?
        .success()
        .stderr(predicate::str::contains("(--ka-k and --ka-r-database)"));
    let (a, b) = (evalues(&stored)?, evalues(&given)?);
    assert!(!a.is_empty(), "CED-9 against the BCL2 family gives regions");
    assert_eq!(a, b, "the same fit given by hand gives the same E-values");

    // --ka-k alone keeps the closed form, so the E-values differ.
    let closed = temp_dir.path().join("closed.csv");
    search(&closed, &["--ka-k", &k])?
        .success()
        .stderr(predicate::str::contains("r_database 1.000 (--ka-k, closed-form lambda)"));
    assert_ne!(a, evalues(&closed)?);

    search(&temp_dir.path().join("x.csv"), &["--ka-r-database", &r_database])?
        .failure()
        .stderr(predicate::str::contains("--ka-k"));
    search(&temp_dir.path().join("y.csv"), &["--ka-k", &k, "--ka-r-database", "0"])?
        .failure()
        .stderr(predicate::str::contains("--ka-r-database must be positive"));
    Ok(())
}

/// A bad `--ka-k` or `--ka-r-database` is refused even with seed extension off, and before
/// the target index is opened (the target here does not exist).
#[test]
fn test_cli_ka_bad_values_fail_with_scoring_off() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let missing_index = temp_dir.path().join("no_such_index.db");
    let out = temp_dir.path().join("out.csv");
    let run = |extra: &[&str]| {
        let mut cmd = kmerseek();
        cmd.args([
            "search",
            "--query",
            TEST_CED9_FASTA,
            "--target",
            missing_index.to_str().unwrap(),
            "--output",
            out.to_str().unwrap(),
            "--extend-mismatch-penalty",
            "0",
        ]);
        cmd.args(extra);
        Ok::<_, Box<dyn std::error::Error>>(cmd.assert())
    };
    run(&["--ka-r-database=-3", "--ka-k", "0.03"])?
        .failure()
        .stderr(predicate::str::contains("--ka-r-database must be positive"));
    run(&["--ka-k", "inf"])?.failure().stderr(predicate::str::contains("--ka-k must be positive"));
    Ok(())
}

/// One calibration query gives too few score bins to fit, so nothing is stored; three
/// give a fit that leans on the seed end of the curve, which the index step says out
/// loud and writes out as a survival curve.
#[test]
fn test_cli_ka_fit_on_few_queries_warns_and_writes_the_survival_curve(
) -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index = |n_queries: &str, null: &str, survival: &std::path::Path| {
        let stem = survival.file_stem().unwrap().to_str().unwrap();
        let out = temp_dir.path().join(format!("index_{n_queries}_{null}_{stem}.db"));
        let mut cmd = kmerseek();
        // The fits below were measured with Pr(same) from each region.
        cmd.args([
            "index",
            "--pr-same-from",
            "region",
            "--input",
            TEST_FASTA_GZ,
            "--output",
            out.to_str().unwrap(),
            "--ksize",
            "12",
            "--alphabet",
            "hp",
            "--ka-queries",
            n_queries,
            "--ka-null",
            null,
            // The numbers below are those of the m x n count.
            "--ka-area",
            "residues",
            "--ka-survival-out",
            survival.to_str().unwrap(),
        ]);
        Ok::<_, Box<dyn std::error::Error>>(cmd.assert())
    };

    let unfit = temp_dir.path().join("unfit.csv");
    index("1", "database", &unfit)?.success().stderr(predicate::str::contains(
        "1 queries gave 416 regions and 1 shuffled queries gave 447 chance regions, but \
         fewer than 4 score bins above the peak hold 30 of each, too few to fit; nothing \
         stored. Raise --ka-reference-shuffles when the chance regions are what ran out, \
         --ka-queries when both did.",
    ));
    assert!(!unfit.exists(), "no fit, no curve to write");
    // The shuffled null searches no reference, so the message does not point at
    // --ka-reference-shuffles.
    index("1", "shuffled", &temp_dir.path().join("unfit_shuffled.csv"))?.success().stderr(
        predicate::str::contains(
            "1 queries gave 361 regions, but fewer than 4 score bins above the peak hold 30 of \
             them, too few to fit; nothing stored. Raise --ka-queries.",
        ),
    );

    // Shuffled queries have no relatives, so no reference is searched and none is announced.
    index("3", "shuffled", &temp_dir.path().join("shuffled.csv"))?
        .success()
        .stderr(predicate::str::contains(
            "Fitting r_database and K on 3 shuffled sequences (mismatch penalty 2, give-up margin 8)...",
        ))
        .stderr(predicate::str::contains(
            "fitted now: 3 shuffled queries, 1457 regions; r_database 0.734 per nat of lambda S",
        ))
        .stderr(predicate::str::contains("K 0.0050, fit on x 6.0..9.5, rms 0.111\n"));

    let survival = temp_dir.path().join("survival.csv");
    index("3", "database", &survival)?
        .success()
        .stderr(predicate::str::contains(
            "Fitting r_database and K on 3 database sequences (mismatch penalty 2, give-up \
             margin 8); the fit stops where their counts rise above the same sequences \
             shuffled-dipeptide...",
        ))
        .stderr(predicate::str::contains(
            "fitted now: 3 database queries, 1567 regions; r_database 0.916 per nat of lambda S \
             (1 = closed form holds; closed form 0.481 at the database's match probability \
             0.500), K 0.0150, fit on x 6.0..9.0, rms 0.072; shuffled-dipeptide reference \
             slope 0.694 over the same bins",
        ))
        .stderr(predicate::str::contains(
            "WARNING: the fit has only 6 bins (x 6.0..9.0) below the relatives at x none.",
        ))
        .stderr(predicate::str::contains(format!(
            "Survival curve written to {}",
            survival.display()
        )));

    // A survival path that cannot be written fails the run, but only after the fit is
    // stored, and the error names the path.
    let unwritable = temp_dir.path().join("missing_dir").join("s.csv");
    index("3", "database", &unwritable)?
        .failure()
        .stderr(predicate::str::contains(
            "Stored in the index for --extend-mismatch-penalty 2 --extend-xdrop 8",
        ))
        .stderr(predicate::str::contains(format!(
            "could not write --ka-survival-out {}",
            unwritable.display()
        )));

    let mut reader = csv::Reader::from_path(&survival)?;
    assert_eq!(
        reader.headers()?.iter().collect::<Vec<_>>(),
        [
            "x",
            "n_regions_at_least",
            "fitted_n_regions_at_least",
            "reference_n_regions_at_least",
            "in_fit",
            "r_database",
            "k",
            "lambda_analytic",
            "match_probability",
            "null",
            "reference",
            "mismatch_penalty",
            "xdrop",
            "n_queries",
            "n_reference_queries",
            "n_reference_regions",
            "query_residues",
            "database_residues",
            "bin_width",
            "pr_same_from",
            "ka_area",
            "mean_region_length",
            "mean_region_length_from",
        ]
    );
    let rows: Vec<csv::StringRecord> = reader.records().collect::<Result<_, _>>()?;
    assert_eq!(rows.len(), 29, "one row per half-nat bin of x from 2 to 16");
    assert_eq!((&rows[0][0], &rows[28][0]), ("2.000", "16.000"));
    // The lowest bin holds every region (1567 seeds and up); the fit window is x 6.0..9.0.
    assert_eq!(&rows[0][1], "1567");
    assert_eq!(&rows[0][4], "false");
    let in_fit: Vec<&str> = rows.iter().filter(|r| &r[4] == "true").map(|r| &r[0]).collect();
    assert_eq!(in_fit, ["6.000", "6.500", "7.000", "7.500", "8.000", "8.500"]);
    // Lowest bin: 1567 regions, the fitted line far above at 34,939 (the seed floor bends
    // the curve there); the shuffled-dipeptide reference has no count in this bin.
    assert_eq!((&rows[0][1], &rows[0][2], &rows[0][3]), ("1567", "34938.50998453395", ""));
    // The top bin is one region, above the fitted line's 0.095, and the reference never
    // got there. The line is written at full precision so its tail can be plotted on a log
    // axis.
    assert_eq!((&rows[28][1], &rows[28][2], &rows[28][3]), ("1", "0.09476199040546565", ""));
    // Fit constants repeat on every row; the last ones are the rule and the count of places
    // the fit was made with. A `residues` fit uses no mean region length.
    let constants = |r: &csv::StringRecord| r.iter().skip(5).map(str::to_owned).collect::<Vec<_>>();
    assert!(rows.iter().all(|r| constants(r) == constants(&rows[0])));
    assert_eq!(
        constants(&rows[0]),
        [
            "0.9155522737866966",
            "0.014990945184001661",
            "0.48120853696601995",
            "0.5000011360087127",
            "database",
            "shuffled-dipeptide",
            "2",
            "8",
            "3",
            "3",
            "1525",
            "1566",
            "9288",
            "0.5",
            "region",
            "residues",
            "",
            ""
        ]
    );
    Ok(())
}

/// Lowest `region_evalue` per pair and rows by `region_n_chained`.
type LowestAndChains =
    (std::collections::BTreeMap<(String, String), f64>, std::collections::BTreeMap<u32, usize>);

/// Each pair's lowest `region_evalue` in a `kmerseek search` of every fixture protein against
/// `index`, with `flags` and `--max-evalue cap`, and how many rows are chains of each size.
fn lowest_evalue_per_pair(
    index: &std::path::Path,
    out: &std::path::Path,
    flags: &[&str],
    cap: &str,
) -> Result<LowestAndChains, Box<dyn std::error::Error>> {
    kmerseek()
        .args(["search", "--query", TEST_FASTA_GZ, "--target"])
        .arg(index)
        .arg("--output")
        .arg(out)
        .args(["--ksize", "12", "--alphabet", "hp", "--max-evalue", cap])
        .args(flags)
        .assert()
        .success();
    let mut lowest = std::collections::BTreeMap::new();
    let mut by_members = std::collections::BTreeMap::new();
    for record in csv::Reader::from_path(out)?.deserialize::<SearchResultCsv>() {
        let record = record?;
        *by_members.entry(record.region_n_chained).or_insert(0) += 1;
        let e = record.region_evalue.unwrap_or(f64::INFINITY);
        let best = lowest.entry((record.query_name, record.target_name)).or_insert(e);
        *best = f64::min(*best, e);
    }
    Ok((lowest, by_members))
}

/// Turning chaining on never drops a pair or raises its lowest E-value. A chain's E-value adds
/// its members' scores and then charges for the chance of finding that many regions (Karlin
/// and Altschul's sum statistic), so a weak member can make it higher than its strongest
/// member's own; such a chain is not made as it stands.
/// BCL-xL (B2CL1) against BOK is that case: its best region (BCL-xL residues 129 to 228) has
/// E = 4.70e-4, and chained with a weak region at 88 to 103 (E = 36) it would have 1.28e-3,
/// above the cap of 1e-3, so a chained search would drop the pair. (Values from this search
/// with --max-evalue inf, with and without the rule in `chain_regions`.) The README section
/// "E-values in the CSV" draws both regions residue by residue
/// (docs/images/bclxl_bok_matched_regions_hp_k12.png).
#[test]
fn test_cli_chaining_never_drops_a_pair() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index = temp_dir.path().join("target_index.db");
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output"])
        .arg(&index)
        .args(["--ksize", "12", "--alphabet", "hp", "--ka-queries", "0"])
        .assert()
        .success();
    let extend = ["--extend-mismatch-penalty", "2", "--ka-k", "0.03", "--pr-same-from", "pair"];
    let chain = [&extend[..], &["--chain-max-gap", "100", "--chain-max-shift", "50"]].concat();
    let cap = "1e-3";
    let (plain, _) =
        lowest_evalue_per_pair(&index, &temp_dir.path().join("plain.csv"), &extend, cap)?;
    let (chained, by_members) =
        lowest_evalue_per_pair(&index, &temp_dir.path().join("chain.csv"), &chain, cap)?;
    // 14 ordered pairs of the 25 proteins have a region at E <= 1e-3, all between Bcl-2
    // family members or between BNIP3 and BNIP3L (printed by this search, hp k = 12).
    assert_eq!(plain.len(), 14);
    // Chaining may lower a pair's E-value (a chain better than its best member is made), so
    // the check is "kept, and no worse". Of the 113 rows of the 14 pairs, one is a chain of two
    // regions: BCL-xL against BCL-2, BCL-xL residues 4 to 25 and 80 to 124, E = 0.10, below
    // the better region's own 0.84. It is not that pair's best row. No chain here loses a weak
    // end region and keeps the rest: BCL-xL/BOK's has two regions, so what is left is one row.
    // The unit tests test_chain_regions_drops_a_weak_end_member_and_chains_the_rest and
    // test_chain_regions_lets_the_closing_region_join_after_a_weak_end_is_dropped cover that.
    let expected_members = std::collections::BTreeMap::from([(1, 112), (2, 1)]);
    assert_eq!(by_members, expected_members);
    for (pair, &e_plain) in &plain {
        let e_chained = chained.get(pair).copied();
        assert!(e_chained.is_some_and(|e| e <= e_plain), "{pair:?}: {e_plain} -> {e_chained:?}");
    }
    let b2cl1_bok = chained.iter().find(|((q, t), _)| q.contains("B2CL1") && t.contains("BOK_"));
    // exp and ln may differ in the last bit between platforms, so compare to 1e-12.
    let (_, &e_b2cl1_bok) = b2cl1_bok.ok_or("no B2CL1/BOK pair in the chained search")?;
    assert_relative_eq!(e_b2cl1_bok, 0.000_470_471_629_575_944_74, max_relative = 1e-12);
    Ok(())
}

/// No column of `kmerseek search` output holds `inf` or `NaN`, exact, extended with and
/// without a positive lambda, or chained. A missing value is an empty field: an awk filter
/// reads "inf" as 0, so `E <= 10000` kept every row that had no E-value. Every row has a
/// `region_evalue` and a `region_evalue_source`, since the fixture stores its sequences.
#[test]
fn test_cli_search_writes_no_inf() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let target_index_path = temp_dir.path().join("target_index.db");
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output"])
        .arg(&target_index_path)
        .args(["--ksize", "12", "--alphabet", "hp", "--ka-queries", "0"])
        .assert()
        .success();
    let extend = ["--extend-mismatch-penalty", "2", "--ka-k", "0.03"];
    let no_lambda = ["--extend-mismatch-penalty", "0.67", "--ka-k", "0.03"];
    let chain = ["--chain-max-gap", "30", "--chain-max-shift", "10"];
    // Rows by region_evalue_source. At penalty 2 every pair here has a positive lambda
    // (HP pairs sit near pr_same 0.5, below 2/3); at 0.67 none does (the cutoff is 0.401).
    // With pr_same from the pair's two whole proteins, chaining joins two of
    // the 330 extended regions into the one `ka_chain` row; from the region it joins none
    // here. `protein`, also accepted for `pair`, gives the same rows as `pair`. The index
    // stores the default, `region-length-scaled`, which the searches without
    // --pr-same-from count by: its row counts match `pair`'s exact and extended ones. The exact
    // search under `region` writes the same 331 rows: exact regions do not depend on
    // Pr(same), only their E-values do. Every pair is written (--max-evalue inf), so these
    // are all of CED-9's regions against the 25 fixture proteins.
    let pair = ["--pr-same-from", "pair"];
    let protein = ["--pr-same-from", "protein"];
    let region = ["--pr-same-from", "region"];
    type Search<'a> = (&'a str, Vec<&'a str>, &'a [(&'a str, usize)]);
    let searches: [Search; 7] = [
        ("exact", vec![], &[("run_step", 331)]),
        ("exact, pr_same from the region", region.to_vec(), &[("run_step", 331)]),
        ("extended", extend.to_vec(), &[("ka", 330)]),
        ("no_lambda", no_lambda.to_vec(), &[("run_step", 326)]),
        (
            "chained",
            [extend.as_slice(), chain.as_slice(), pair.as_slice()].concat(),
            &[("ka", 328), ("ka_chain", 1)],
        ),
        (
            "chained, pair spelled protein",
            [extend.as_slice(), chain.as_slice(), protein.as_slice()].concat(),
            &[("ka", 328), ("ka_chain", 1)],
        ),
        (
            "chained, pr_same from the region",
            [extend.as_slice(), chain.as_slice(), region.as_slice()].concat(),
            &[("ka", 330)],
        ),
    ];
    for (name, extra, expected) in searches {
        let out = temp_dir.path().join(format!("{name}.csv"));
        kmerseek()
            .args(["search", "--query", TEST_CED9_FASTA, "--target"])
            .arg(&target_index_path)
            .arg("--output")
            .arg(&out)
            .args(["--ksize", "12", "--alphabet", "hp", "--min-shared-kmers", "0"])
            // Every pair, so every row's E-value is checked, not only those under the cut.
            .args(["--max-evalue", "inf"])
            .args(extra)
            .assert()
            .success();
        let mut reader = csv::Reader::from_path(&out)?;
        let header = reader.headers()?.clone();
        let column = |name: &str| header.iter().position(|h| h == name).unwrap();
        let (evalue, source) = (column("region_evalue"), column("region_evalue_source"));
        let mut sources: Vec<(String, usize)> = Vec::new();
        for record in reader.records() {
            let record = record?;
            for (h, field) in header.iter().zip(record.iter()) {
                // Whole fields only: a residue string can hold the letters I, N, F in a row.
                let lower = field.to_ascii_lowercase();
                let not_finite = ["inf", "-inf", "infinity", "-infinity", "nan"];
                assert!(!not_finite.contains(&lower.as_str()), "{name}: {h} = {field}");
            }
            assert_ne!(&record[evalue], "", "{name}");
            match sources.iter_mut().find(|(s, _)| s == &record[source]) {
                Some((_, n)) => *n += 1,
                None => sources.push((record[source].to_string(), 1)),
            }
        }
        let expected: Vec<(String, usize)> =
            expected.iter().map(|&(s, n)| (s.to_string(), n)).collect();
        assert_eq!(sources, expected, "{name}");
    }
    Ok(())
}

/// `kmerseek calibrate` adds a Karlin-Altschul fit for one more mismatch penalty and
/// give-up margin to a finished index, so a search at that penalty reads it instead of
/// fitting its own. A penalty nobody fitted still has no fit.
#[test]
fn test_cli_calibrate_stores_a_second_penalty() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    let index_path = index_path.to_str().unwrap();
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(["--ksize", "12", "--alphabet", "hp_lehninger2", "--ka-queries", "0"])
        .assert()
        .success();

    kmerseek()
        .args(["calibrate", "--target", index_path])
        .args(["--extend-mismatch-penalty", "1.5", "--extend-xdrop", "6", "--ka-queries", "25"])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "Stored in the index for --extend-mismatch-penalty 1.5 --extend-xdrop 6",
        ));

    let search =
        |extra: &[&str]| -> Result<assert_cmd::assert::Assert, Box<dyn std::error::Error>> {
            Ok(kmerseek()
                .args(["search", "--query", TEST_CED9_FASTA, "--target", index_path])
                .args(["--output", temp_dir.path().join("out.csv").to_str().unwrap()])
                .args(["--ka-queries", "0"])
                .args(extra)
                .assert())
        };
    search(&["--extend-mismatch-penalty", "1.5", "--extend-xdrop", "6"])?
        .success()
        .stderr(predicate::str::contains("(stored in the index: 25 database queries"));
    search(&["--extend-mismatch-penalty", "2"])?.success().stderr(predicate::str::contains(
        "Karlin-Altschul: no fit (the index has none for mismatch penalty 2, give-up margin 8",
    ));
    // Under another Pr(same) rule the stored fit still sets the penalty for its give-up
    // margin, 1.5 for 6 rather than the fallback 2, though its K is not used.
    search(&["--pr-same-from", "region-scaled", "--extend-xdrop", "6"])?
        .success()
        .stderr(predicate::str::contains("Seed extension: mismatch penalty 1.5, give-up margin 6"))
        .stderr(predicate::str::contains("so their K is not used"));

    // --ka-queries 0 fits nothing; this index counted its classes when it was built, so
    // there is nothing to store either.
    kmerseek()
        .args(["calibrate", "--target", index_path, "--ka-queries", "0"])
        .assert()
        .success()
        .stderr(predicate::str::contains("The index already stores its class counts"));
    // With --ka-queries 0 a flag that only sets up a fit would do nothing, so it is
    // refused before the index is opened.
    kmerseek()
        .args(["calibrate", "--target", index_path, "--ka-queries", "0"])
        .args(["--extend-xdrop", "6", "--ka-survival-out", "unused.csv"])
        .assert()
        .failure()
        .stderr(predicate::str::contains(
            "--ka-queries 0 makes no fit, so --extend-xdrop, --ka-survival-out would do nothing",
        ));
    // A bad penalty is refused before the index is opened, with the index's wording: the
    // default --ka-queries, 200, asks for a fit, so the penalty is checked.
    kmerseek()
        .args(["calibrate", "--target", index_path, "--extend-mismatch-penalty=-1"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("--extend-mismatch-penalty must be above 0 (got -1)"));
    Ok(())
}

/// `kmerseek index` of the 25 BCL-2-like proteins at hp_lehninger2 k = 12, fitted on 25
/// queries, with `extra` arguments.
fn index_first25(index_path: &str, extra: &[&str]) -> assert_cmd::assert::Assert {
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(["--ksize", "12", "--alphabet", "hp_lehninger2", "--ka-queries", "25"])
        .args(extra)
        .assert()
        .success()
}

/// CED-9 searched against `index_path`, with `extra` arguments.
fn search_ced9(
    index_path: &str,
    out: &std::path::Path,
    extra: &[&str],
) -> assert_cmd::assert::Assert {
    kmerseek()
        .args(["search", "--query", TEST_CED9_FASTA, "--target", index_path])
        .args(["--output", out.to_str().unwrap(), "--max-evalue", "inf"])
        .args(extra)
        .assert()
}

/// What a search says of an index made by kmerseek 0.6.1 or earlier.
const RESIDUES_LINE: &str = "Search area: residues (the index does not say how its fit counts \
                             places, so it was made by kmerseek 0.6.1 or earlier: m x n)";

/// How places are counted is chosen when a fit is made, so `kmerseek search` has no
/// `--ka-area`. On `calibrate` it is kept when left out and replaced when given.
#[test]
fn ka_area_flag_only_on_index_and_calibrate() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let (index_path, out) = (temp_dir.path().join("t.db"), temp_dir.path().join("out.csv"));
    let index_path = index_path.to_str().unwrap();
    // The default of hp_lehninger2, then the count asked for.
    index_first25(index_path, &[])
        .stderr(predicate::str::contains("  Search area: residues (E-values count"));
    let by_length = temp_dir.path().join("score_length.db");
    index_first25(by_length.to_str().unwrap(), &["--ka-area", "score-length"])
        .stderr(predicate::str::contains("  Search area: score-length (E-values count the"));
    search_ced9(index_path, &out, &["--ka-area", "score-length"])
        .failure()
        .stderr(predicate::str::contains("unexpected argument '--ka-area'"));
    let calibrate = |extra: &[&str]| {
        kmerseek()
            .args(["calibrate", "--target", index_path, "--ka-queries", "25"])
            .args(extra)
            .assert()
            .success()
    };
    let (by_length, residues) = ("  Search area: score-length (", "  Search area: residues (");
    calibrate(&["--ka-area", "score-length"]).stderr(predicate::str::contains(by_length));
    calibrate(&[]).stderr(predicate::str::contains(by_length));
    calibrate(&["--ka-area", "residues"]).stderr(predicate::str::contains(residues));
    calibrate(&[]).stderr(predicate::str::contains(residues));
    search_ced9(index_path, &out, &[])
        .success()
        .stderr(predicate::str::contains("Search area: residues (the index's fit counts m x n"))
        .stderr(predicate::str::contains(RESIDUES_LINE).not());
    calibrate(&["--ka-area", "score-length"]).stderr(predicate::str::contains(by_length));
    search_ced9(index_path, &out, &[]).success().stderr(predicate::str::contains(by_length));
    // A fit made during the search counts as the stored fit does.
    search_ced9(index_path, &out, &["--extend-mismatch-penalty", "3", "--ka-queries", "25"])
        .success()
        .stderr(predicate::str::contains("(fitted now: 25 database queries"))
        .stderr(predicate::str::contains(by_length));
    Ok(())
}

/// An index as kmerseek 0.6.1 wrote it, without sequence lengths or a count for its fit, is
/// searched with m n and says so once. New indexes in `hp_lehninger2` count m n too, so the
/// line suggests no other count. `kmerseek calibrate --ka-area score-length` counts its
/// sequence lengths and stores that count.
#[test]
fn old_index_reads_as_residues() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let (index_path, out) = (temp_dir.path().join("t.db"), temp_dir.path().join("out.csv"));
    let index_path = index_path.to_str().unwrap();
    index_first25(index_path, &["--ka-area", "residues"]);
    search_ced9(index_path, &out, &[]).success();
    let before = sorted_lines(&out)?;
    crate::ProteomeIndex::open_for_calibration(index_path)?.drop_search_area_keys()?;
    search_ced9(index_path, &out, &[])
        .success()
        .stderr(predicate::str::contains(RESIDUES_LINE).count(1))
        .stderr(predicate::str::contains("kmerseek calibrate").not());
    assert_eq!(sorted_lines(&out)?, before);

    let calibrate = ["calibrate", "--target", index_path, "--ka-queries", "25"];
    kmerseek()
        .args(calibrate)
        .assert()
        .success()
        .stderr(predicate::str::contains("Search area: residues ("))
        .stderr(predicate::str::contains("not divided by places").not());
    kmerseek()
        .args(calibrate)
        .args(["--ka-area", "score-length"])
        .assert()
        .success()
        .stderr(predicate::str::contains("Counting the lengths of 25 stored sequences"))
        .stderr(predicate::str::contains("region counts not divided by places").count(1))
        .stderr(predicate::str::contains("Search area: score-length ("));
    search_ced9(index_path, &out, &[])
        .success()
        .stderr(predicate::str::contains("Search area: score-length ("));
    assert_ne!(sorted_lines(&out)?, before);
    Ok(())
}

/// In an alphabet whose new indexes count `score-length`, a search on an old index prints the
/// command that moves its fit to that count and keeps the rest: the penalty and give-up margin,
/// here 3 and 9 instead of the default 2 and 8, and the queries, seed and null of the fit.
#[test]
fn old_index_prints_a_command_that_keeps_its_scoring() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let (index_path, out) = (temp_dir.path().join("t.db"), temp_dir.path().join("out.csv"));
    let index_path = index_path.to_str().unwrap();
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(["--ksize", "12", "--alphabet", "hp_thomas_dill2", "--ka-queries", "20"])
        .args(["--ka-seed", "7", "--ka-null", "shuffled", "--ka-area", "residues"])
        .args(["--extend-mismatch-penalty", "3", "--extend-xdrop", "9"])
        .assert()
        .success();
    crate::ProteomeIndex::open_for_calibration(index_path)?.drop_search_area_keys()?;
    let command = format!(
        "calibrate --target {index_path} --extend-mismatch-penalty 3 --extend-xdrop 9 \
         --ka-queries 20 --ka-seed 7 --ka-null shuffled --ka-area score-length"
    );
    search_ced9(index_path, &out, &[]).success().stderr(predicate::str::contains(format!(
        "{RESIDUES_LINE}. To count only the places where a chance region fits, run `kmerseek \
         {command}`"
    )));
    kmerseek().args(command.split(' ')).assert().success();
    let fits = crate::ProteomeIndex::open_for_search(index_path)?.ka_calibrations()?;
    let settings: Vec<_> = fits
        .iter()
        .map(|f| (f.scoring.mismatch_penalty, f.scoring.xdrop, f.n_queries, f.seed, f.null))
        .collect();
    assert_eq!(settings, [(3.0, 9.0, 20, 7, crate::evalue::DecoyNull::Shuffled)]);
    search_ced9(index_path, &out, &[])
        .success()
        .stderr(predicate::str::contains("Search area: score-length ("));
    Ok(())
}

/// A refused fit leaves nothing in the index that says which count was asked for, so the
/// message names the flag to pass again. Without it `kmerseek calibrate` counts `residues`.
#[test]
fn refused_score_length_fit_says_how_to_keep_the_count() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("t.db");
    let index_path = index_path.to_str().unwrap();
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path, "--ksize", "12"])
        .args(["--alphabet", "hp", "--ka-queries", "1", "--ka-area", "score-length"])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "nothing stored. Raise --ka-reference-shuffles when the chance regions are what ran \
             out, --ka-queries when both did. A search will have to fit its own r_database and K \
             or be given --ka-k. Give `kmerseek calibrate` --ka-area score-length again to count \
             places that way: without it, it counts `residues`.",
        ));
    kmerseek()
        .args(["calibrate", "--target", index_path, "--ka-queries", "25"])
        .assert()
        .success()
        .stderr(predicate::str::contains("Search area: residues ("));

    // Refused again, now with a stored fit, which stays: the message must not say it is gone.
    let one_query = ["calibrate", "--target", index_path, "--ka-queries", "1"];
    let kept = "The fit the index already holds for this penalty and give-up margin is \
                unchanged, and searches use it.";
    kmerseek()
        .args(one_query)
        .assert()
        .success()
        .stderr(predicate::str::contains(format!("{kept}\n")));
    kmerseek().args(one_query).args(["--ka-area", "score-length"]).assert().success().stderr(
        predicate::str::contains(format!(
            "{kept} Give `kmerseek calibrate` --ka-area score-length again to count places that \
             way: without it, it counts `residues`."
        )),
    );
    Ok(())
}

/// An alphabet without a choice of its own in `calibration_defaults` counts `score-length`.
/// Without the sequence lengths that count needs, the search stops and names the command that
/// counts them again, and that command repairs the index.
#[test]
fn ka_area_general_default_needs_sequence_lengths() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let (index_path, out) = (temp_dir.path().join("t.db"), temp_dir.path().join("out.csv"));
    let index_path = index_path.to_str().unwrap();
    let by_length = "Search area: score-length (";
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(["--ksize", "7", "--alphabet", "dayhoff6", "--ka-queries", "25"])
        .assert()
        .success()
        .stderr(predicate::str::contains(by_length));
    search_ced9(index_path, &out, &[]).success().stderr(predicate::str::contains(by_length));

    crate::ProteomeIndex::open_for_calibration(index_path)?.drop_length_counts()?;
    search_ced9(index_path, &out, &[])
        .failure()
        .stderr(predicate::str::contains("no usable sequence lengths"))
        .stderr(predicate::str::contains(format!(
            "run `kmerseek calibrate --target {index_path} --extend-mismatch-penalty 2 \
             --extend-xdrop 8 --ka-queries 25 --ka-seed 1 --ka-null database --ka-reference \
             shuffled-dipeptide --ka-area score-length` (add --ka-reference-shuffles if"
        )));
    // At a penalty the index has no fit for, the search would fit one, with the same lengths.
    search_ced9(index_path, &out, &["--extend-mismatch-penalty", "3"])
        .failure()
        .stderr(predicate::str::contains("no usable sequence lengths"));
    kmerseek()
        .args(["calibrate", "--target", index_path, "--ka-queries", "25"])
        .args(["--ka-area", "score-length"])
        .assert()
        .success();
    search_ced9(index_path, &out, &[]).success().stderr(predicate::str::contains(by_length));
    Ok(())
}

/// The `--ka-survival-out` CSV of a `score-length` fit gives each bin's mean region length and
/// where it came from, and a fitted curve that follows the counts over the bins of the fit.
#[test]
fn survival_csv_of_a_score_length_fit() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let (index_path, csv_path) = (temp_dir.path().join("t.db"), temp_dir.path().join("fit.csv"));
    let extra = ["--ka-null", "shuffled", "--ka-survival-out", csv_path.to_str().unwrap()];
    index_first25(
        index_path.to_str().unwrap(),
        &[&extra[..], &["--ka-area", "score-length"]].concat(),
    );
    let mut reader = csv::Reader::from_path(&csv_path)?;
    let header = reader.headers()?.clone();
    let rows: Vec<csv::StringRecord> = reader.records().collect::<Result<_, _>>()?;
    let get = |row: &csv::StringRecord, name: &str| {
        row[header.iter().position(|h| h == name).unwrap()].to_string()
    };
    assert!(rows.iter().all(|row| get(row, "ka_area") == "score-length"));
    let sources: std::collections::BTreeSet<String> =
        rows.iter().map(|row| get(row, "mean_region_length_from")).collect();
    assert_eq!(sources, ["above", "below", "own"].map(String::from).into());
    let in_fit = rows.iter().filter(|row| get(row, "in_fit") == "true").map(|row| {
        let number = |name: &str| get(row, name).parse::<f64>().unwrap();
        let fitted = number("fitted_n_regions_at_least");
        (number("x"), number("n_regions_at_least"), fitted, number("mean_region_length"))
    });
    // x, regions at or above it, the same by the fit, mean region length: read off this test's
    // own CSV, so they only show a change. `search::ka_calibration_tests::
    // score_length_fit_reads_the_same_bins` works K and r_database out by hand, for another fit
    // of the same proteins.
    let expected = [
        (7.0, 2489.0, 2506.028_241_522_357, 20.936_170_212_765_96),
        (7.5, 1596.0, 1641.673_873_404_242_8, 24.401_119_402_985_074),
        (8.0, 1060.0, 1077.816_386_281_969_7, 26.291_545_189_504_372),
        (8.5, 717.0, 706.691_686_894_625_5, 29.128_404_669_260_7),
        (9.0, 460.0, 463.776_976_542_325_9, 30.849_710_982_658_96),
        (9.5, 287.0, 303.758_890_458_851_3, 33.056_603_773_584_904),
        (10.0, 181.0, 198.654_539_600_002_75, 36.676_470_588_235_3),
        (10.5, 113.0, 130.202_103_260_366_3, 39.720_930_232_558_14),
    ];
    assert_eq!(in_fit.clone().count(), 8);
    for (row, wanted) in in_fit.zip(expected) {
        assert_eq!((row.0, row.1), (wanted.0, wanted.1));
        assert_relative_eq!(row.2, wanted.2, max_relative = 1e-9);
        assert_relative_eq!(row.3, wanted.3, max_relative = 1e-12);
    }
    Ok(())
}

/// The lines of a file in sorted order: a parallel search writes its rows in any order.
fn sorted_lines(path: &std::path::Path) -> std::io::Result<Vec<String>> {
    let mut lines: Vec<String> = std::fs::read_to_string(path)?.lines().map(String::from).collect();
    lines.sort();
    Ok(lines)
}

/// `--ka-area residues` gives the fit and the E-values kmerseek 0.6.1 gave: the numbers here
/// are from a build of commit 84cda78 on the same files. They are compared to 12 digits, since
/// the last bits of exp() differ between processors. On one machine the two builds' search rows
/// were identical byte for byte, and so were the fits' columns that both write, also on the
/// E. coli and yeast proteomes (`docs/ka_area/README.md`).
#[test]
fn residues_matches_before() -> Result<(), Box<dyn std::error::Error>> {
    struct Before {
        setting: [&'static str; 4],
        r_database: f64,
        k: f64,
        regions: usize,
        lowest_ka_evalue: f64,
        ka_bits: f64,
    }
    let before = [
        Before {
            setting: ["--alphabet", "hp_lehninger2", "--ksize", "12"],
            r_database: 0.8918656458391961,
            k: 0.01336623715891442,
            regions: 329,
            lowest_ka_evalue: 0.7371434385643179,
            ka_bits: 4750.757935839892,
        },
        Before {
            setting: ["--alphabet", "gbmr4", "--ksize", "8"],
            r_database: 0.8467915772843717,
            k: 0.040100350829935114,
            regions: 1390,
            lowest_ka_evalue: 0.2631887820916697,
            ka_bits: 17227.397976053886,
        },
    ];
    for (i, before) in before.iter().enumerate() {
        let temp_dir = tempdir()?;
        let (index_path, out) = (temp_dir.path().join("t.db"), temp_dir.path().join("out.csv"));
        kmerseek()
            .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path.to_str().unwrap()])
            .args(["--ka-queries", "25", "--ka-area", "residues"])
            .args(before.setting)
            .assert()
            .success();
        let fits = crate::ProteomeIndex::open_for_search(&index_path)?.ka_calibrations()?;
        assert_relative_eq!(fits[0].r_database, before.r_database, max_relative = 1e-12);
        assert_relative_eq!(fits[0].k, before.k, max_relative = 1e-12);

        search_ced9(index_path.to_str().unwrap(), &out, &before.setting[..2]).success();
        let mut reader = csv::Reader::from_path(&out)?;
        let header = reader.headers()?.clone();
        let column = |name: &str| header.iter().position(|h| h == name).unwrap();
        let (evalue, bits) = (column("region_ka_evalue"), column("region_ka_bits"));
        let rows: Vec<csv::StringRecord> = reader.records().collect::<Result<_, _>>()?;
        assert_eq!(rows.len(), before.regions, "setting {i}");
        let evalues = rows.iter().map(|r| r[evalue].parse::<f64>().unwrap());
        let lowest = evalues.fold(f64::INFINITY, f64::min);
        assert_relative_eq!(lowest, before.lowest_ka_evalue, max_relative = 1e-12);
        let total_bits: f64 = rows.iter().map(|r| r[bits].parse::<f64>().unwrap()).sum();
        assert_relative_eq!(total_bits, before.ka_bits, max_relative = 1e-12);
    }
    Ok(())
}

/// `--ka-k` comes with no count of places, so a search with it counts m n even on an index
/// whose own fit is `score-length`, and says so.
#[test]
fn ka_k_uses_residues() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let out = temp_dir.path().join("out.csv");
    let paths = ["score-length", "residues"].map(|area| {
        let path = temp_dir.path().join(format!("{area}.db"));
        index_first25(path.to_str().unwrap(), &["--ka-area", area]);
        path
    });
    let rows = paths.map(|path| {
        search_ced9(path.to_str().unwrap(), &out, &["--ka-k", "0.03"])
            .success()
            .stderr(predicate::str::contains("Search area: residues (--ka-k comes with no count"));
        sorted_lines(&out).unwrap()
    });
    // The header and the 329 regions `residues_matches_before` counts for this search.
    assert_eq!(rows[0].len(), 330);
    assert_eq!(rows[0], rows[1]);
    Ok(())
}

/// `--pr-same-from region-length-scaled` is stored in the index like any other rule, and a
/// search given no rule reads it back: it says so on stderr and writes it on every row.
#[test]
fn test_cli_pr_same_rule_region_length_scaled_read_back() -> Result<(), Box<dyn std::error::Error>>
{
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    let index_path = index_path.to_str().unwrap();
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(["--ksize", "12", "--alphabet", "hp_lehninger2", "--ka-queries", "0"])
        .args(["--pr-same-from", "region-length-scaled"])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "Pr(same class) rule stored in the index: region-length-scaled",
        ));
    let out = temp_dir.path().join("out.csv");
    kmerseek()
        .args(["search", "--query", TEST_CED9_FASTA, "--target", index_path])
        .args(["--output", out.to_str().unwrap(), "--ka-queries", "0"])
        .assert()
        .success()
        .stderr(predicate::str::contains("Pr(same class) from: region-length-scaled;"));
    let mut reader = csv::Reader::from_path(&out)?;
    let column = reader.headers()?.iter().position(|h| h == "pr_same_from").unwrap();
    let rules: std::collections::BTreeSet<String> =
        reader.records().map(|r| r.map(|r| r[column].to_string())).collect::<Result<_, _>>()?;
    let expected = std::collections::BTreeSet::from(["region-length-scaled".to_string()]);
    assert_eq!(rules, expected);
    Ok(())
}

/// The index keeps the one `--pr-same-from` rule its fits were made with. A search uses it
/// when given none; another rule leaves the stored fit's K unused, still extends at its
/// penalty and give-up margin, and prints a warning only when the index holds a fit.
/// `kmerseek calibrate` refuses another rule when it fits. On an index without class
/// counts, as kmerseek 0.5.1 wrote them, a `region-database` search stops and names the
/// command that counts them, `kmerseek calibrate --ka-queries 0`, which stores them and no
/// fit, and accepts any --pr-same-from since it makes no fit.
#[test]
fn test_cli_pr_same_rule_and_class_counts_only() -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    let index_path = index_path.to_str().unwrap();
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(["--ksize", "12", "--alphabet", "hp_lehninger2", "--ka-queries", "0"])
        .args(["--pr-same-from", "region-scaled"])
        .assert()
        .success()
        .stderr(predicate::str::contains("Pr(same class) rule stored in the index: region-scaled"));
    let out = temp_dir.path().join("out.csv");
    let search = |extra: &[&str]| {
        kmerseek()
            .args(["search", "--query", TEST_CED9_FASTA, "--target", index_path])
            .args(["--output", out.to_str().unwrap(), "--ka-queries", "0"])
            .args(extra)
            .assert()
    };
    // No fit stored yet, so another rule leaves nothing unused and there is no warning.
    search(&["--pr-same-from", "region"])
        .success()
        .stderr(predicate::str::contains("WARNING").not())
        .stderr(predicate::str::contains("Seed extension: off"));
    kmerseek()
        .args(["calibrate", "--target", index_path, "--ka-queries", "25"])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "Stored in the index for --extend-mismatch-penalty 2 --extend-xdrop 8 \
             --pr-same-from region-scaled",
        ));
    kmerseek()
        .args(["calibrate", "--target", index_path, "--pr-same-from", "region"])
        .assert()
        .failure()
        .stderr(predicate::str::contains(
            "--pr-same-from region: this index's fits are made with --pr-same-from \
             region-scaled",
        ));

    search(&[])
        .success()
        .stderr(predicate::str::contains("Pr(same class) from: region-scaled;"))
        .stderr(predicate::str::contains("(stored in the index: 25 database queries"))
        .stderr(predicate::str::contains("WARNING: --pr-same-from").not());
    search(&["--pr-same-from", "region", "--extend-mismatch-penalty", "2"])
        .success()
        .stderr(predicate::str::contains(
            "WARNING: --pr-same-from region is not the rule this index's fits were made with \
             (region-scaled)",
        ))
        .stderr(predicate::str::contains("was made with --pr-same-from region-scaled, not region"));
    // Without --extend-mismatch-penalty the stored fit still sets how regions are extended.
    search(&["--pr-same-from", "region"])
        .success()
        .stderr(predicate::str::contains("Seed extension: mismatch penalty 2, give-up margin 8"));
    // Every row says which rule it was counted by.
    let mut reader = csv::Reader::from_path(&out)?;
    let column = reader.headers()?.iter().position(|h| h == "pr_same_from").unwrap();
    let rules: std::collections::BTreeSet<String> =
        reader.records().map(|r| r.map(|r| r[column].to_string())).collect::<Result<_, _>>()?;
    assert_eq!(rules, std::collections::BTreeSet::from(["region".to_string()]));

    crate::ProteomeIndex::open_for_calibration(index_path)?.drop_class_counts()?;
    search(&["--pr-same-from", "region-database"]).failure().stderr(predicate::str::contains(
        format!("`kmerseek calibrate --target {index_path} --ka-queries 0`"),
    ));
    kmerseek()
        .args(["calibrate", "--target", index_path, "--ka-queries", "0"])
        .args(["--pr-same-from", "region-database"])
        .assert()
        .success()
        .stderr(predicate::str::contains("Stored class counts: 9288 residues in 2 classes"))
        .stderr(predicate::str::contains("Fitting").not());
    search(&["--pr-same-from", "region-database"]).success();
    Ok(())
}

/// An index that stores no `--pr-same-from` rule, as kmerseek 0.5.1 wrote every index, is
/// searched as `region` when no rule is given, with a warning that names why and the
/// default of new indexes, and mentions fits only when the index holds one. The warning is
/// not printed when a rule is given, nor for an index that stores one. An index that stores
/// a rule but holds no fit for it is searched with exact regions when no --extend-* flag is
/// given, with a note that says how to extend.
#[test]
fn test_cli_search_warns_on_an_index_without_a_stored_rule(
) -> Result<(), Box<dyn std::error::Error>> {
    let temp_dir = tempdir()?;
    let index_path = temp_dir.path().join("target_index.db");
    let index_path = index_path.to_str().unwrap();
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", index_path])
        .args(["--ksize", "12", "--alphabet", "hp_lehninger2", "--ka-queries", "0"])
        .assert()
        .success();
    let out = temp_dir.path().join("out.csv");
    let search = |extra: &[&str]| {
        kmerseek()
            .args(["search", "--query", TEST_CED9_FASTA, "--target", index_path])
            .args(["--output", out.to_str().unwrap(), "--ka-queries", "0"])
            .args(extra)
            .assert()
    };
    let no_fit_note = "NOTE: the index holds no Karlin-Altschul fit for --pr-same-from \
                       region-length-scaled, so \
                       regions stay exact runs; pass --extend-mismatch-penalty (with \
                       --ka-queries or --ka-k) or run `kmerseek calibrate`.";
    search(&[])
        .success()
        .stderr(predicate::str::contains("Pr(same class) from: region-length-scaled;"))
        .stderr(predicate::str::contains(no_fit_note))
        .stderr(predicate::str::contains("Seed extension: off (regions are exact runs)"))
        .stderr(predicate::str::contains("stores no --pr-same-from rule").not());
    search(&["--extend-mismatch-penalty", "0"])
        .success()
        .stderr(predicate::str::contains("holds no Karlin-Altschul fit").not());

    crate::ProteomeIndex::open_for_calibration(index_path)?.drop_pr_same_rule()?;
    let warning = "WARNING: this index stores no --pr-same-from rule, so it is searched as \
                   `region`. New indexes default to `region-length-scaled`: pass --pr-same-from \
                   region-length-scaled to search this one that way, or build it again with \
                   `kmerseek index`.";
    search(&[])
        .success()
        .stderr(predicate::str::contains(warning))
        .stderr(predicate::str::contains("Pr(same class) from: region;"))
        .stderr(predicate::str::contains("holds no Karlin-Altschul fit").not());

    // `kmerseek calibrate` on it fits under `region` and says the rule is not stored; the
    // fit adds the fits clause to the warning.
    kmerseek()
        .args(["calibrate", "--target", index_path, "--ka-queries", "25"])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "Pr(same class) from: region (no rule stored; read as region)",
        ))
        .stderr(predicate::str::contains("--pr-same-from region\n"));
    let warning_with_fits = "WARNING: this index stores no --pr-same-from rule, so it is \
                             searched as `region`, and its Karlin-Altschul fits are read as \
                             `region` fits. New indexes default to `region-length-scaled`";
    search(&["--extend-mismatch-penalty", "0"])
        .success()
        .stderr(predicate::str::contains(warning_with_fits));
    search(&["--pr-same-from", "pair"])
        .success()
        .stderr(predicate::str::contains("Pr(same class) from: pair;"))
        .stderr(predicate::str::contains("stores no --pr-same-from rule").not());
    Ok(())
}
