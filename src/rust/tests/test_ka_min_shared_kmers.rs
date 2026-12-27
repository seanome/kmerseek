//! `--ka-min-shared-kmers`: how many k-mers a pair must share for the Karlin-Altschul fit to
//! count its regions, where the number is stored, and what a search says when its own
//! `--min-shared-kmers` differs.

use std::error::Error;
use std::fs::{read_to_string, File};
use std::io::Read;
use std::path::{Path, PathBuf};

use assert_cmd::prelude::*;
use flate2::read::GzDecoder;
use predicates::prelude::*;
use tempfile::{tempdir, TempDir};

use crate::alphabets::Alphabet;
use crate::evalue::{calibration_defaults, DecoyNull};
use crate::index::ProteomeIndex;
use crate::search::{ExtensionScoring, KaCalibrationSettings, ProteinSearcher};
use crate::tests::test_cli::kmerseek;
use crate::tests::test_fixtures::{TEST_CED9_FASTA, TEST_FASTA_GZ};

/// 300 human UniProt entries that a search for BCL2 returns: enough k-mers for a wwmj5 fit.
const HUMAN_300: &str =
    "tests/testdata/fasta/uniprotkb_BCL2_AND_model_organism_9606_2025_02_06.fasta.gz";
const SETTING: [&str; 4] = ["--ksize", "12", "--alphabet", "hp_lehninger2"];
const SCORING: ExtensionScoring = ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 };

/// An index of the 25 BCL-2-like proteins, and what `kmerseek index` printed.
struct Built {
    dir: TempDir,
    log: String,
}

impl Built {
    fn path(&self) -> PathBuf {
        self.dir.path().join("index.db")
    }
}

fn build(index_args: &[&str]) -> Result<Built, Box<dyn Error>> {
    let mut built = Built { dir: tempdir()?, log: String::new() };
    let run = kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ])
        .args(["--output", built.path().to_str().unwrap()])
        .args(SETTING)
        .args(index_args)
        .assert()
        .success();
    built.log = String::from_utf8(run.get_output().stderr.clone())?;
    Ok(built)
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

fn stored_numbers(index: &Path) -> Result<Vec<(ExtensionScoring, usize)>, Box<dyn Error>> {
    Ok(ProteomeIndex::open_for_search(index)?.ka_min_shared_kmers()?)
}

/// The number belongs to `index` and `calibrate`. A search has one number,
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
fn calibrate_keeps_the_stored_number() -> Result<(), Box<dyn Error>> {
    let default = build(&[])?;
    assert!(default.log.contains("Counting pairs sharing at least 2 k-mers"), "{}", default.log);
    assert_eq!(stored_numbers(&default.path())?, [(SCORING, 2)]);

    let index = build(&["--ka-min-shared-kmers", "1"])?;
    assert!(index.log.contains("Counting pairs sharing at least 1 k-mer ("), "{}", index.log);
    let calibrate = |args: &[&str]| {
        kmerseek()
            .args(["calibrate", "--target", index.path().to_str().unwrap()])
            .args(args)
            .assert()
            .success();
    };
    calibrate(&[]);
    assert_eq!(stored_numbers(&index.path())?, [(SCORING, 1)]);
    calibrate(&["--extend-mismatch-penalty", "3"]);
    let penalty_3 = ExtensionScoring { mismatch_penalty: 3.0, ..SCORING };
    assert_eq!(stored_numbers(&index.path())?, [(SCORING, 1), (penalty_3, 1)]);
    calibrate(&["--ka-min-shared-kmers", "4"]);
    assert_eq!(stored_numbers(&index.path())?, [(SCORING, 4), (penalty_3, 1)]);
    // The two fits no longer share a number, so a third scoring gets the default.
    calibrate(&["--extend-mismatch-penalty", "1.5"]);
    let penalty_1_5 = ExtensionScoring { mismatch_penalty: 1.5, ..SCORING };
    assert_eq!(stored_numbers(&index.path())?, [(SCORING, 4), (penalty_3, 1), (penalty_1_5, 2)]);
    Ok(())
}

/// A search that makes its own fit counts the pairs it would report: its fit is the one
/// `kmerseek index --ka-min-shared-kmers N` makes for the search's `--min-shared-kmers N`.
#[test]
fn search_time_fit_counts_the_pairs_it_reports() -> Result<(), Box<dyn Error>> {
    let unfitted = build(&["--ka-queries", "0"])?;
    let mut fits = Vec::new();
    for n in ["1", "2", "3"] {
        let args = ["--extend-mismatch-penalty", "2", "--min-shared-kmers", n];
        let search = search_log(&unfitted.path(), &args)?;
        let index = build(&["--ka-min-shared-kmers", n])?;
        assert_eq!(fitted_now(&search), fitted_now(&index.log), "{n}");
        assert!(!search.contains("this index was fitted on"), "{search}");
        fits.push(fitted_now(&search).to_string());
    }
    fits.dedup();
    assert_eq!(fits.len(), 3, "each number gives its own fit: {fits:?}");
    Ok(())
}

/// Turn an index into one made before the number was stored: a fit on pairs sharing 1
/// k-mer and no record of the number.
fn build_old(scoring: ExtensionScoring) -> Result<Built, Box<dyn Error>> {
    let built = build(&["--ka-queries", "0"])?;
    let mut searcher = ProteinSearcher::new(ProteomeIndex::open_for_calibration(built.path())?)?;
    let settings = KaCalibrationSettings {
        scoring,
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

/// An index that stores a fit but no number is one an older kmerseek made, on pairs
/// sharing 1 k-mer: a search that needs 1 has nothing to say about it. `kmerseek calibrate`
/// then fits it with the default number and stores it.
#[test]
fn old_index_reads_as_one() -> Result<(), Box<dyn Error>> {
    let old = build_old(SCORING)?;
    assert_eq!(stored_numbers(&old.path())?, []);
    let log = search_log(&old.path(), &["--min-shared-kmers", "1"])?;
    assert!(log.contains("(stored in the index: "), "{log}");
    assert!(!log.contains("this index was fitted on"), "{log}");
    kmerseek().args(["calibrate", "--target", old.path().to_str().unwrap()]).assert().success();
    assert_eq!(stored_numbers(&old.path())?, [(SCORING, 2)]);

    // The same when the index has since been given a number for another scoring.
    let old = build_old(SCORING)?;
    let calibrate = |args: &[&str]| {
        kmerseek()
            .args(["calibrate", "--target", old.path().to_str().unwrap()])
            .args(args)
            .assert()
            .success();
    };
    calibrate(&["--extend-mismatch-penalty", "3", "--ka-min-shared-kmers", "1"]);
    calibrate(&[]);
    let penalty_3 = ExtensionScoring { mismatch_penalty: 3.0, ..SCORING };
    assert_eq!(stored_numbers(&old.path())?, [(penalty_3, 1), (SCORING, 2)]);
    Ok(())
}

/// The arguments of the `kmerseek` command a message prints between backticks.
fn command_in(message: &str) -> &str {
    message.split('`').nth(1).unwrap().strip_prefix("kmerseek ").unwrap()
}

/// The command a mismatch warning gives fits the scoring the search used, so the same search
/// has nothing to warn about afterwards.
#[test]
fn the_warnings_command_fixes_the_mismatch() -> Result<(), Box<dyn Error>> {
    let index = build(&["--extend-mismatch-penalty", "3", "--extend-xdrop", "6"])?;
    let search = ["--min-shared-kmers", "3"];
    let log = search_log(&index.path(), &search)?;
    let warning = log.lines().find(|line| line.contains("WARNING: this index was")).expect(&log);
    let command = command_in(warning);
    kmerseek().args(command.split(' ')).assert().success();
    let scoring = ExtensionScoring { mismatch_penalty: 3.0, xdrop: 6.0 };
    assert_eq!(stored_numbers(&index.path())?, [(scoring, 3)]);
    let log = search_log(&index.path(), &search)?;
    assert!(!log.contains("this index was fitted on"), "{log}");
    Ok(())
}

/// What a search prints when its `--min-shared-kmers` is not the number the fit it uses was
/// made with, and that it prints nothing when they agree.
#[test]
fn mismatch_messages() -> Result<(), Box<dyn Error>> {
    let mismatch = |index: &Path, n: &str| -> Result<Option<String>, Box<dyn Error>> {
        let log = search_log(index, &["--min-shared-kmers", n])?;
        assert!(log.contains("(stored in the index: "), "{log}");
        Ok(log.lines().find(|l| l.contains("this index was fitted on")).map(|l| l.trim().into()))
    };
    let fit_2 = build(&[])?;
    assert_eq!(mismatch(&fit_2.path(), "2")?, None);
    let calibrate = |index: &Path, n: usize| {
        format!(
            "`kmerseek calibrate --target {} --ka-min-shared-kmers {n} \
             --extend-mismatch-penalty 2 --extend-xdrop 8`",
            index.display()
        )
    };
    assert_eq!(
        mismatch(&fit_2.path(), "1")?.unwrap(),
        format!(
            "WARNING: this index was fitted on pairs sharing at least 2 k-mers, the search needs \
             1; E-values are likely too low. Search with --min-shared-kmers 2, or run {} to fit \
             it for this search.",
            calibrate(&fit_2.path(), 1)
        )
    );
    let fit_1 = build(&["--ka-min-shared-kmers", "1"])?;
    // Given by flag, 1 is a choice, so a default search warns: the Note is for a fit nobody chose.
    let warning = mismatch(&fit_1.path(), "2")?.unwrap();
    assert!(warning.starts_with("WARNING: this index was fitted on pairs sharing at least 1 k-mer"));
    assert_eq!(
        mismatch(&fit_1.path(), "3")?.unwrap(),
        format!(
            "WARNING: this index was fitted on pairs sharing at least 1 k-mer, the search needs \
             3; E-values are likely too high. Search with --min-shared-kmers 1, or run {} to fit \
             it for this search.",
            calibrate(&fit_1.path(), 3)
        )
    );
    // A pair sharing no k-mer is never compared, so 0 asks for the same pairs as 1.
    assert_eq!(mismatch(&fit_1.path(), "0")?, None);
    let old = build_old(SCORING)?;
    assert_eq!(
        mismatch(&old.path(), "2")?.unwrap(),
        format!(
            "Note: this index was fitted on pairs sharing 1 k-mer, the search needs 2; E-values \
             are likely too high. Rebuild it or run {}.",
            calibrate(&old.path(), 2)
        )
    );
    Ok(())
}

/// The Note on an older index names the penalty and give-up margin its fit was made with, so
/// running its command leaves later searches extending the same way, with nothing to say.
#[test]
fn the_notes_command_keeps_the_scoring() -> Result<(), Box<dyn Error>> {
    let scoring = ExtensionScoring { mismatch_penalty: 3.0, xdrop: 6.0 };
    let old = build_old(scoring)?;
    let extension = "mismatch penalty 3, give-up margin 6";
    let log = search_log(&old.path(), &[])?;
    assert!(log.contains(extension), "{log}");
    let note = log.lines().find(|line| line.contains("Note: this index was")).expect(&log);
    kmerseek().args(command_in(note).split(' ')).assert().success();
    assert_eq!(stored_numbers(&old.path())?, [(scoring, 2)]);
    let log = search_log(&old.path(), &[])?;
    assert!(log.contains(extension), "{log}");
    assert!(!log.contains("this index was fitted on"), "{log}");
    Ok(())
}

/// Fitting a stored penalty and give-up margin again leaves the one a default search picks
/// unchanged: with margins 8 and 6 stored, it is the first, 8.
#[test]
fn a_refit_keeps_the_default_scoring() -> Result<(), Box<dyn Error>> {
    let index = build(&[])?;
    let calibrate = |args: &[&str]| {
        kmerseek()
            .args(["calibrate", "--target", index.path().to_str().unwrap()])
            .args(args)
            .assert()
            .success();
    };
    calibrate(&["--extend-xdrop", "6"]);
    calibrate(&["--ka-min-shared-kmers", "3"]);
    let log = search_log(&index.path(), &[])?;
    assert!(log.contains("mismatch penalty 2, give-up margin 8"), "{log}");
    Ok(())
}

/// A fit put in without its number must not inherit the number of the fit it replaces.
#[test]
fn a_fit_without_a_number_drops_the_old_one() -> Result<(), Box<dyn Error>> {
    let built = build(&[])?;
    let index = ProteomeIndex::open_for_calibration(built.path())?;
    let fit = index.ka_calibration(SCORING)?.unwrap();
    assert_eq!(index.ka_min_shared_kmers()?, [(SCORING, 2)]);
    index.put_ka_calibration(&fit, &[])?;
    assert_eq!(index.ka_min_shared_kmers()?, []);
    Ok(())
}

/// An older fit counts as made on 1, so beside a fit made on 4 a third scoring gets the
/// default.
#[test]
fn an_older_fit_counts_as_one() -> Result<(), Box<dyn Error>> {
    let old = build_old(SCORING)?;
    let calibrate = |args: &[&str]| {
        kmerseek()
            .args(["calibrate", "--target", old.path().to_str().unwrap()])
            .args(args)
            .assert()
            .success();
    };
    calibrate(&["--extend-mismatch-penalty", "3", "--ka-min-shared-kmers", "4"]);
    calibrate(&["--extend-mismatch-penalty", "1.5"]);
    let at = |mismatch_penalty| ExtensionScoring { mismatch_penalty, ..SCORING };
    assert_eq!(stored_numbers(&old.path())?, [(at(3.0), 4), (at(1.5), 2)]);
    Ok(())
}

/// 200 shared k-mers are more than enough pairs of the 25 proteins have, so no fit is made. The
/// message names what to lower, and `kmerseek calibrate` says the earlier fit is kept.
#[test]
fn a_refused_fit_says_what_happens_next() -> Result<(), Box<dyn Error>> {
    let unfitted = build(&["--ka-queries", "0"])?;
    let search = ["--extend-mismatch-penalty", "2", "--min-shared-kmers", "200"];
    let log = search_log(&unfitted.path(), &search)?;
    assert!(log.contains("a lower --min-shared-kmers counts more pairs"), "{log}");
    let index = build(&[])?;
    kmerseek()
        .args(["calibrate", "--target", index.path().to_str().unwrap()])
        .args(["--ka-min-shared-kmers", "200"])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "The index keeps its earlier fit for this penalty and give-up margin, made on pairs \
             sharing at least 2 k-mers",
        ));
    assert_eq!(stored_numbers(&index.path())?, [(SCORING, 2)]);
    Ok(())
}

/// `kmerseek index` refuses the number when it makes no fit to use it.
#[test]
fn index_refuses_the_number_without_a_fit() {
    kmerseek()
        .args(["index", "--input", TEST_FASTA_GZ, "--output", "unused.db"])
        .args(["--ka-queries", "0", "--ka-min-shared-kmers", "3"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("and --ka-queries 0 makes none"));
}

fn read_gz(path: &str) -> Result<String, Box<dyn Error>> {
    let mut text = String::new();
    GzDecoder::new(File::open(path)?).read_to_string(&mut text)?;
    Ok(text)
}

/// Whether two CSV fields are the same text, or the same number but for the last digits that
/// one platform's `exp` and `ln` round differently from another's.
fn same_field(now: &str, before: &str) -> bool {
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs());
    now == before || matches!((now.parse(), before.parse()), (Ok(a), Ok(b)) if close(a, b))
}

fn assert_same_csv(now: &str, before: &str) {
    assert_eq!(now.lines().count(), before.lines().count());
    for (now, before) in now.lines().zip(before.lines()) {
        let same = now.split(',').count() == before.split(',').count()
            && now.split(',').zip(before.split(',')).all(|(n, b)| same_field(n, b));
        assert!(same, "now:    {now}\nbefore: {before}");
    }
}

/// `--ka-min-shared-kmers 1` is the fit kmerseek made before the option existed. The two files
/// are what the commit before it (84cda78) wrote on Linux for the 25 BCL-2-like proteins, by
/// `kmerseek index --ka-survival-out`, and for CED-9 searched against that index.
#[test]
fn fit_on_one_matches_before() -> Result<(), Box<dyn Error>> {
    let out = tempdir()?;
    let (fit, hits) = (out.path().join("fit.csv"), out.path().join("hits.csv"));
    let on_1 = ["--ka-min-shared-kmers", "1", "--ka-survival-out", fit.to_str().unwrap()];
    let index = build(&on_1)?;
    kmerseek()
        .args(["search", "--query", TEST_CED9_FASTA, "--target", index.path().to_str().unwrap()])
        .args(["--output", hits.to_str().unwrap()])
        .args(SETTING)
        .assert()
        .success();
    let before = |name| read_gz(&format!("tests/testdata/ka_min_shared_kmers_1/{name}.csv.gz"));
    let fit_before = before("bcl2_first25.hp_lehninger2.k12.fit")?;
    // The older file has every column but the last, the number itself.
    let now: Vec<String> = read_to_string(fit)?
        .lines()
        .map(|line| {
            let (before, number) = line.rsplit_once(',').unwrap();
            assert!(["min_shared_kmers", "1"].contains(&number), "{line}");
            before.to_string()
        })
        .collect();
    assert_same_csv(&now.join("\n"), &fit_before);
    let hits_before = before("ced9_vs_bcl2_first25.hp_lehninger2.k12.hits")?;
    assert_same_csv(&read_to_string(hits)?, &hits_before);
    Ok(())
}

/// wwmj5 is fitted on pairs sharing 1 k-mer unless told otherwise, by the index and by a search
/// that makes its own fit. A default search, which needs 2, prints a Note that asks for nothing.
#[test]
fn wwmj5_is_fitted_on_pairs_sharing_one_kmer() -> Result<(), Box<dyn Error>> {
    let dir = tempdir()?;
    let setting = ["--ksize", "11", "--alphabet", "wwmj5"];
    let index = |name: &str, args: &[&str]| -> Result<(PathBuf, String), Box<dyn Error>> {
        let path = dir.path().join(name);
        let run = kmerseek()
            .args(["index", "--input", HUMAN_300, "--output", path.to_str().unwrap()])
            .args(setting)
            .args(args)
            .assert()
            .success();
        Ok((path, String::from_utf8(run.get_output().stderr.clone())?))
    };
    let search = |index: &Path, args: &[&str]| -> Result<String, Box<dyn Error>> {
        let run = kmerseek()
            .args(["search", "--query", TEST_CED9_FASTA, "--target", index.to_str().unwrap()])
            .args(["--output", dir.path().join("hits.csv").to_str().unwrap()])
            .args(setting)
            .args(args)
            .assert()
            .success();
        Ok(String::from_utf8(run.get_output().stderr.clone())?)
    };
    let (fitted, log) = index("fitted.db", &[])?;
    assert!(log.contains("Counting pairs sharing at least 1 k-mer ("), "{log}");
    assert_eq!(stored_numbers(&fitted)?, [(SCORING, 1)]);
    let (unfitted, _) = index("unfitted.db", &["--ka-queries", "0"])?;
    let own_fit = search(&unfitted, &["--extend-mismatch-penalty", "2"])?;
    assert_eq!(fitted_now(&own_fit), fitted_now(&log));
    assert!(own_fit.contains("The fit counted pairs sharing at least 1 k-mer"), "{own_fit}");

    let note = "Note: this index was fitted on pairs sharing 1 k-mer, the default for wwmj5; the \
                search needs 2. Keep it: fitting wwmj5 on 2 made E-values less accurate on E. \
                coli.";
    let default = search(&fitted, &[])?;
    assert!(default.contains(note), "{default}");
    let one = search(&fitted, &["--min-shared-kmers", "1"])?;
    assert!(!one.contains("this index was fitted on"), "{one}");
    let three = search(&fitted, &["--min-shared-kmers", "3"])?;
    assert!(three.contains("WARNING: this index was fitted on pairs"), "{three}");
    Ok(())
}

/// Every alphabet but two is fitted on pairs sharing 2 k-mers.
#[test]
fn two_alphabets_default_to_one() {
    let on_1: Vec<&str> = Alphabet::all()
        .iter()
        .map(|alphabet| alphabet.to_moltype())
        .filter(|name| calibration_defaults(name).min_shared_kmers == 1)
        .collect();
    assert_eq!(on_1, ["wwmj5", "funcgroups8"]);
}

/// The default fit of the 25 BCL-2-like proteins, hp_lehninger2 k = 12 (short, because 25
/// proteins share too few longer k-mers to fit on). The regions and the line were also worked
/// out by a separate Python copy of the fit during review: 9,828 regions, r_database 0.892,
/// K 0.0133.
#[test]
fn the_default_fit_is_pinned() -> Result<(), Box<dyn Error>> {
    let index = ProteomeIndex::open_for_search(build(&[])?.path())?;
    let fit = index.ka_calibration(SCORING)?.unwrap();
    assert_eq!(fit.n_regions, 9_828);
    assert_eq!(
        (format!("{:.3}", fit.r_database), format!("{:.4}", fit.k)),
        ("0.892".into(), "0.0133".into())
    );
    Ok(())
}

/// Too few shared k-mers left to fit on: the index stores nothing and says which flag to lower.
#[test]
fn a_refused_fit_names_the_flag() -> Result<(), Box<dyn Error>> {
    let refused = build(&["--ka-min-shared-kmers", "200"])?;
    assert!(refused.log.contains("there is no line to fit; nothing stored"), "{}", refused.log);
    let hint = "A lower --ka-min-shared-kmers (now 200) counts more pairs.";
    assert!(refused.log.contains(hint), "{}", refused.log);
    assert_eq!(stored_numbers(&refused.path())?, []);
    Ok(())
}
