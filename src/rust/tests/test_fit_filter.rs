//! `--ka-min-shared-kmers`: how many k-mers a pair must share for the Karlin-Altschul fit to
//! count its regions, where the number is stored, and what a search says when its own
//! `--min-shared-kmers` differs.

use std::error::Error;
use std::path::{Path, PathBuf};

use assert_cmd::prelude::*;
use predicates::prelude::*;
use tempfile::{tempdir, TempDir};

use crate::evalue::DecoyNull;
use crate::index::ProteomeIndex;
use crate::search::{ExtensionScoring, KaCalibrationSettings, ProteinSearcher};
use crate::tests::test_cli::kmerseek;
use crate::tests::test_fixtures::{TEST_CED9_FASTA, TEST_FASTA_GZ};

const SETTING: [&str; 4] = ["--ksize", "12", "--alphabet", "hp_lehninger2"];
const SCORING: ExtensionScoring = ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 };

/// An index of the 25 BCL-2-like proteins, and what `kmerseek index` printed.
struct Built {
    _dir: TempDir,
    path: PathBuf,
    log: String,
}

fn build(index_args: &[&str]) -> Result<Built, Box<dyn Error>> {
    let dir = tempdir()?;
    let path = dir.path().join("index.db");
    let run = kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", path.to_str().unwrap()])
        .args(SETTING)
        .args(index_args)
        .assert()
        .success();
    let log = String::from_utf8(run.get_output().stderr.clone())?;
    Ok(Built { _dir: dir, path, log })
}

/// What `kmerseek search` prints for CED-9 against `index`.
fn search_log(index: &Path, search_args: &[&str]) -> Result<String, Box<dyn Error>> {
    let out = tempdir()?;
    let run = kmerseek()
        .args(["search", "--query", TEST_CED9_FASTA, "--target", index.to_str().unwrap()])
        .args(["--output", out.path().join("hits.csv").to_str().unwrap()])
        .args(SETTING)
        .args(search_args)
        .assert()
        .success();
    Ok(String::from_utf8(run.get_output().stderr.clone())?)
}

/// The fit a log line describes: from "database queries," to the end of the line, less the
/// closing bracket a search puts after it.
fn fitted_now(log: &str) -> &str {
    let line = log.lines().find(|line| line.contains("fitted now: ")).expect(log);
    line.split("fitted now: ").nth(1).unwrap().trim_end_matches(')')
}

fn stored_filters(index: &Path) -> Result<Vec<(ExtensionScoring, usize)>, Box<dyn Error>> {
    Ok(ProteomeIndex::open_for_search(index)?.ka_min_shared_kmers()?)
}

/// The fit filter belongs to `index` and `calibrate`. A search has one number,
/// `--min-shared-kmers`, so the fit it makes cannot differ from what it reports.
#[test]
fn ka_min_shared_kmers_only_on_index_and_calibrate() {
    let help = |command: &str| kmerseek().args([command, "--help"]).assert().success();
    for command in ["index", "calibrate"] {
        help(command).stdout(predicate::str::contains("--ka-min-shared-kmers <N>"));
    }
    kmerseek()
        .args(["search", "--query", TEST_CED9_FASTA, "--target", "missing.db"])
        .args(["--ka-min-shared-kmers", "2"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("unexpected argument '--ka-min-shared-kmers'"));
    // A pair that shares no k-mer is never compared, so 0 would mean the same as 1.
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--ka-min-shared-kmers", "0"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("invalid value '0' for '--ka-min-shared-kmers <N>'"));
}

/// `kmerseek index` stores 2 unless told otherwise and prints it. `kmerseek calibrate`
/// keeps the stored number for the same scoring and for a new one, unless given another.
#[test]
fn calibrate_keeps_the_stored_fit_filter() -> Result<(), Box<dyn Error>> {
    let default = build(&[])?;
    assert!(default.log.contains("Fitted on pairs sharing at least 2 k-mers"), "{}", default.log);
    assert_eq!(stored_filters(&default.path)?, [(SCORING, 2)]);

    let index = build(&["--ka-min-shared-kmers", "1"])?;
    assert!(index.log.contains("Fitted on pairs sharing at least 1 k-mer ("), "{}", index.log);
    let calibrate = |args: &[&str]| {
        kmerseek()
            .args(["calibrate", "--target", index.path.to_str().unwrap()])
            .args(args)
            .assert()
            .success();
    };
    calibrate(&[]);
    assert_eq!(stored_filters(&index.path)?, [(SCORING, 1)]);
    calibrate(&["--extend-mismatch-penalty", "3"]);
    let penalty_3 = ExtensionScoring { mismatch_penalty: 3.0, ..SCORING };
    assert_eq!(stored_filters(&index.path)?, [(SCORING, 1), (penalty_3, 1)]);
    calibrate(&["--ka-min-shared-kmers", "4"]);
    assert_eq!(stored_filters(&index.path)?, [(penalty_3, 1), (SCORING, 4)]);
    Ok(())
}

/// A search that makes its own fit counts the pairs it would report: its fit is the one
/// `kmerseek index --ka-min-shared-kmers N` makes for the search's `--min-shared-kmers N`.
#[test]
fn search_time_fit_uses_search_filter() -> Result<(), Box<dyn Error>> {
    let unfitted = build(&["--ka-queries", "0"])?;
    let mut fits = Vec::new();
    for n in ["1", "2", "3"] {
        let args = ["--extend-mismatch-penalty", "2", "--min-shared-kmers", n];
        let search = search_log(&unfitted.path, &args)?;
        let index = build(&["--ka-min-shared-kmers", n])?;
        assert_eq!(fitted_now(&search), fitted_now(&index.log), "{n}");
        assert!(!search.contains("this index was fitted on"), "{search}");
        fits.push(fitted_now(&search).to_string());
    }
    fits.dedup();
    assert_eq!(fits.len(), 3, "each filter gives its own fit: {fits:?}");
    Ok(())
}

/// Turn an index into one made before the fit filter was stored: a fit on pairs sharing 1
/// k-mer and no record of the filter.
fn build_old() -> Result<Built, Box<dyn Error>> {
    let built = build(&["--ka-queries", "0"])?;
    let mut searcher = ProteinSearcher::new(ProteomeIndex::open_for_calibration(&built.path)?)?;
    let settings = KaCalibrationSettings {
        scoring: SCORING,
        null: DecoyNull::Database,
        reference: DecoyNull::default(),
        reference_shuffles: 1,
        n_queries: 25,
        seed: 1,
        min_shared_kmers: 1,
    };
    let fit = searcher.calibrate_ka(settings)?.fitted.expect("25 queries give a fit");
    searcher.index().put_ka_calibration(&fit, &[])?;
    Ok(built)
}

/// An index that stores a fit but no fit filter is one an older kmerseek made, on pairs
/// sharing 1 k-mer: a search that needs 1 has nothing to say about it. `kmerseek calibrate`
/// then fits it with the default filter and stores the number.
#[test]
fn old_index_reads_as_one() -> Result<(), Box<dyn Error>> {
    let old = build_old()?;
    assert_eq!(stored_filters(&old.path)?, []);
    let log = search_log(&old.path, &["--min-shared-kmers", "1"])?;
    assert!(log.contains("(stored in the index: "), "{log}");
    assert!(!log.contains("this index was fitted on"), "{log}");
    kmerseek().args(["calibrate", "--target", old.path.to_str().unwrap()]).assert().success();
    assert_eq!(stored_filters(&old.path)?, [(SCORING, 2)]);

    // The same when the index has since been given a filter for another scoring.
    let old = build_old()?;
    let calibrate = |args: &[&str]| {
        let target = ["calibrate", "--target", old.path.to_str().unwrap()];
        kmerseek().args(target).args(args).assert().success();
    };
    calibrate(&["--extend-mismatch-penalty", "3", "--ka-min-shared-kmers", "1"]);
    calibrate(&[]);
    let penalty_3 = ExtensionScoring { mismatch_penalty: 3.0, ..SCORING };
    assert_eq!(stored_filters(&old.path)?, [(penalty_3, 1), (SCORING, 2)]);
    Ok(())
}

/// The command a mismatch warning gives fits the scoring the search used, so the same search
/// has nothing to warn about afterwards.
#[test]
fn the_warnings_command_fixes_the_mismatch() -> Result<(), Box<dyn Error>> {
    let index = build(&["--extend-mismatch-penalty", "3", "--extend-xdrop", "6"])?;
    let search = ["--min-shared-kmers", "3"];
    let log = search_log(&index.path, &search)?;
    let warning = log.lines().find(|line| line.contains("WARNING: this index was")).expect(&log);
    let command = warning.split('`').nth(1).unwrap().strip_prefix("kmerseek ").unwrap();
    kmerseek()
        .args(command.split(' '))
        .args(["--target", index.path.to_str().unwrap()])
        .assert()
        .success();
    let scoring = ExtensionScoring { mismatch_penalty: 3.0, xdrop: 6.0 };
    assert_eq!(stored_filters(&index.path)?, [(scoring, 3)]);
    let log = search_log(&index.path, &search)?;
    assert!(!log.contains("this index was fitted on"), "{log}");
    Ok(())
}

/// What a search prints when its `--min-shared-kmers` is not the number the fit it uses was
/// made with, and that it prints nothing when they agree.
#[test]
fn filter_mismatch_messages() -> Result<(), Box<dyn Error>> {
    let mismatch = |index: &Path, n: &str| -> Result<Option<String>, Box<dyn Error>> {
        let log = search_log(index, &["--min-shared-kmers", n])?;
        assert!(log.contains("(stored in the index: "), "{log}");
        Ok(log.lines().find(|l| l.contains("this index was fitted on")).map(|l| l.trim().into()))
    };
    let fit_2 = build(&[])?;
    assert_eq!(mismatch(&fit_2.path, "2")?, None);
    assert_eq!(
        mismatch(&fit_2.path, "1")?.unwrap(),
        "WARNING: this index was fitted on pairs sharing at least 2 k-mers, the search needs 1 \
         (--min-shared-kmers); E-values are too low. Run `kmerseek calibrate \
         --ka-min-shared-kmers 1 --extend-mismatch-penalty 2 --extend-xdrop 8` to fit it for this search."
    );
    let fit_1 = build(&["--ka-min-shared-kmers", "1"])?;
    assert_eq!(
        mismatch(&fit_1.path, "3")?.unwrap(),
        "WARNING: this index was fitted on pairs sharing at least 1 k-mer, the search needs 3 \
         (--min-shared-kmers); E-values are too high. Run `kmerseek calibrate \
         --ka-min-shared-kmers 3 --extend-mismatch-penalty 2 --extend-xdrop 8` to fit it for this search."
    );
    // A pair sharing no k-mer is never compared, so 0 asks for the same pairs as 1.
    assert_eq!(mismatch(&fit_1.path, "0")?, None);
    let old = build_old()?;
    assert_eq!(
        mismatch(&old.path, "2")?.unwrap(),
        "Note: this index was fitted on pairs sharing 1 k-mer, the search needs 2; E-values are \
         slightly too high. Rebuild or run kmerseek calibrate."
    );
    Ok(())
}
