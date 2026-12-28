//! `--ka-min-shared-kmers`: how many k-mers a pair must share for the Karlin-Altschul fit to
//! count its regions, where the number is stored, and what a search says when its own
//! `--min-shared-kmers` differs.

use std::error::Error;
use std::fs::{create_dir, read_to_string, rename, File};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

use assert_cmd::prelude::*;
use flate2::read::GzDecoder;
use predicates::prelude::*;
use tempfile::{tempdir, TempDir};

use crate::alphabets::Alphabet;
use crate::evalue::{calibration_defaults, fit_min_shared_kmers, DecoyNull};
use crate::index::ProteomeIndex;
use crate::search::{ExtensionScoring, KaCalibrationSettings, ProteinSearcher};
use crate::tests::test_cli::kmerseek;
use crate::tests::test_fixtures::{TEST_BLC2_FASTA, TEST_FASTA_GZ, TEST_RIBONUCLEASES_FASTA_GZ};

/// 300 human UniProt entries that a search for BCL2 returns.
const HUMAN_300: &str =
    "tests/testdata/fasta/uniprotkb_BCL2_AND_model_organism_9606_2025_02_06.fasta.gz";
/// 19 is the smallest k at which the human proteome lacks at least one possible k-mer of
/// `hp_lehninger2` (hydrophobic AFGILMPVWY, polar CDEHKNQRST).
const SETTING: [&str; 4] = ["--ksize", "19", "--alphabet", "hp_lehninger2"];
const SCORING: ExtensionScoring = ExtensionScoring { mismatch_penalty: 2.0, xdrop: 8.0 };

/// The default mismatch penalty with another give-up margin.
fn margin(xdrop: f64) -> ExtensionScoring {
    ExtensionScoring { xdrop, ..SCORING }
}

/// An index, and what `kmerseek index` printed.
struct Built {
    dir: TempDir,
    log: String,
}

impl Built {
    fn path(&self) -> PathBuf {
        self.dir.path().join("index.db")
    }
}

/// An index of the 125 ribonucleases. At k = 19 they can be fitted on pairs sharing 1 or 2
/// k-mers with a give-up margin of 8, 6 or 10, and on 1, 2 or 3 with a margin of 4.
fn build(index_args: &[&str]) -> Result<Built, Box<dyn Error>> {
    build_from(TEST_RIBONUCLEASES_FASTA_GZ, index_args)
}

fn build_from(fasta: &str, index_args: &[&str]) -> Result<Built, Box<dyn Error>> {
    let mut built = Built { dir: tempdir()?, log: String::new() };
    let run = kmerseek()
        .args(["index", "--input", fasta])
        .args(["--output", built.path().to_str().unwrap()])
        .args(SETTING)
        .args(index_args)
        .assert()
        .success();
    built.log = String::from_utf8(run.get_output().stderr.clone())?;
    Ok(built)
}

fn calibrate(index: &Path, args: &[&str]) {
    kmerseek()
        .args(["calibrate", "--target", index.to_str().unwrap()])
        .args(args)
        .assert()
        .success();
}

/// What `kmerseek search` prints for human BCL2 against `index`.
fn search_log(index: &Path, search_args: &[&str]) -> Result<String, Box<dyn Error>> {
    let out = tempdir()?;
    let run = kmerseek()
        .args(["search", "--query", TEST_BLC2_FASTA, "--target", index.to_str().unwrap()])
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

/// The number belongs to `index` and `calibrate`. A search has only `--min-shared-kmers`, still
/// 2 by default, which also sets the pairs that a fit of its own counts
/// (`evalue::fit_min_shared_kmers`).
#[test]
fn ka_min_shared_kmers_only_on_index_and_calibrate() {
    // A flag's part of `kmerseek COMMAND --help`: from its name to the next flag's.
    let help = |command: &str, flag: &str| {
        let run = kmerseek().args([command, "--help"]).assert().success();
        let text = String::from_utf8(run.get_output().stdout.clone()).unwrap();
        let from_flag = text.split(&format!("\n      {flag} <N>\n")).nth(1).expect(&text);
        from_flag.split("\n      --").next().unwrap().to_string()
    };
    for command in ["index", "calibrate"] {
        assert!(!help(command, "--ka-min-shared-kmers").contains("[default: "), "{command}");
    }
    assert!(help("search", "--min-shared-kmers").ends_with("[default: 2]\n"));
    kmerseek()
        .args(["search", "--query", TEST_BLC2_FASTA, "--target", "missing.db"])
        .args(["--ka-min-shared-kmers", "2"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("unexpected argument '--ka-min-shared-kmers'"));
    // A pair that shares no k-mer is never compared, so 0 would mean the same as 1.
    kmerseek()
        .args(["index", "--input", HUMAN_300, "--ka-min-shared-kmers", "0"])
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

    let built = build(&["--ka-min-shared-kmers", "1"])?;
    assert!(built.log.contains("Counting pairs sharing at least 1 k-mer ("), "{}", built.log);
    let index = built.path();
    calibrate(&index, &[]);
    assert_eq!(stored_numbers(&index)?, [(SCORING, 1)]);
    calibrate(&index, &["--extend-xdrop", "6"]);
    assert_eq!(stored_numbers(&index)?, [(SCORING, 1), (margin(6.0), 1)]);
    calibrate(&index, &["--extend-xdrop", "4", "--ka-min-shared-kmers", "3"]);
    let three_fits = [(SCORING, 1), (margin(6.0), 1), (margin(4.0), 3)];
    assert_eq!(stored_numbers(&index)?, three_fits);
    // The fits no longer share a number, so another margin gets the default.
    calibrate(&index, &["--extend-xdrop", "10"]);
    assert_eq!(stored_numbers(&index)?, [&three_fits[..], &[(margin(10.0), 2)]].concat());
    Ok(())
}

/// A search that makes its own fit counts the pairs it would report: its fit is the one
/// `kmerseek index --ka-min-shared-kmers N` makes for the search's `--min-shared-kmers N`. Left
/// out, N is 2.
#[test]
fn search_time_fit_counts_the_pairs_it_reports() -> Result<(), Box<dyn Error>> {
    let unfitted = build(&["--ka-queries", "0"])?;
    let own_fit = |args: &[&str]| {
        search_log(&unfitted.path(), &[&["--extend-mismatch-penalty", "2"], args].concat())
    };
    let mut fits = Vec::new();
    for n in ["1", "2"] {
        let search = own_fit(&["--min-shared-kmers", n])?;
        let index = build(&["--ka-min-shared-kmers", n])?;
        assert_eq!(fitted_now(&search), fitted_now(&index.log), "{n}");
        assert!(!search.contains("this index was fitted on"), "{search}");
        fits.push(fitted_now(&search).to_string());
    }
    assert_ne!(fits[0], fits[1]);
    let default = own_fit(&[])?;
    assert!(default.contains("The fit counted pairs sharing at least 2 k-mers"), "{default}");
    assert_eq!(fitted_now(&default), fits[1]);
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
        n_queries: 200,
        seed: 1,
        min_shared_kmers: 1,
    };
    let fit = searcher.calibrate_ka(settings)?.fitted.expect("the ribonucleases give a fit");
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
    calibrate(&old.path(), &[]);
    assert_eq!(stored_numbers(&old.path())?, [(SCORING, 2)]);

    // The same when the index has since been given a number for another scoring.
    let old = build_old(SCORING)?;
    calibrate(&old.path(), &["--extend-xdrop", "6", "--ka-min-shared-kmers", "1"]);
    calibrate(&old.path(), &[]);
    assert_eq!(stored_numbers(&old.path())?, [(margin(6.0), 1), (SCORING, 2)]);
    Ok(())
}

/// Run the `kmerseek` command that a message prints between backticks, the way a user would
/// paste it: through a shell.
fn run_command_in(message: &str) {
    let command = message.split('`').nth(1).unwrap().strip_prefix("kmerseek ").unwrap();
    let binary = kmerseek().get_program().to_str().unwrap().to_string();
    Command::new("sh").args(["-c", &format!("'{binary}' {command}")]).assert().success();
}

/// The command a mismatch warning gives makes the stored fit again on the pairs the search
/// reports, and changes nothing else about it, so the same search has nothing to warn about
/// afterwards. The index sits in a folder whose name a shell would split.
#[test]
fn the_warnings_command_fixes_the_mismatch() -> Result<(), Box<dyn Error>> {
    let settings = "--ka-min-shared-kmers 1 --extend-xdrop 4 --ka-queries 110 --ka-seed 7 \
                    --ka-reference shuffled";
    let built = build(&settings.split(' ').collect::<Vec<_>>())?;
    let folder = built.dir.path().join("Ced9's index");
    create_dir(&folder)?;
    let index = folder.join("index.db");
    rename(built.path(), &index)?;
    let log = search_log(&index, &[])?;
    let warning = log.lines().find(|line| line.contains("WARNING: this index was")).expect(&log);
    run_command_in(warning);
    assert_eq!(stored_numbers(&index)?, [(margin(4.0), 2)]);
    let fit = ProteomeIndex::open_for_search(&index)?.ka_calibration(margin(4.0))?.unwrap();
    assert_eq!(
        (fit.n_queries, fit.seed, fit.null, fit.reference),
        (110, 7, DecoyNull::Database, Some(DecoyNull::Shuffled))
    );
    let log = search_log(&index, &[])?;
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
    // 121 queries: the 125 entries hold 121 different sequences.
    let refit = |index: &Path, n: usize| {
        format!(
            "`kmerseek calibrate --target {} --ka-min-shared-kmers {n} \
             --extend-mismatch-penalty 2 --extend-xdrop 8 --ka-queries 121 --ka-seed 1 \
             --ka-null database --ka-reference shuffled-dipeptide`",
            index.display()
        )
    };
    let fit_2 = build(&[])?;
    assert_eq!(mismatch(&fit_2.path(), "2")?, None);
    assert_eq!(
        mismatch(&fit_2.path(), "1")?.unwrap(),
        format!(
            "WARNING: this index was fitted on pairs sharing at least 2 k-mers, the search needs \
             1; E-values are likely too low. Search with --min-shared-kmers 2, or replace the \
             stored fit, for later searches too, with {}.",
            refit(&fit_2.path(), 1)
        )
    );
    let fit_1 = build(&["--ka-min-shared-kmers", "1"])?;
    // Given by flag, 1 is a choice, so a default search warns: the Note is for a fit nobody chose.
    let warning = mismatch(&fit_1.path(), "2")?.unwrap();
    assert!(warning.starts_with("WARNING: this index was fitted on pairs sharing at least 1 "));
    assert_eq!(
        mismatch(&fit_1.path(), "3")?.unwrap(),
        format!(
            "WARNING: this index was fitted on pairs sharing at least 1 k-mer, the search needs \
             3; E-values are likely too high. Search with --min-shared-kmers 1, or replace the \
             stored fit, for later searches too, with {}.",
            refit(&fit_1.path(), 3)
        )
    );
    // A pair sharing no k-mer is never compared, so 0 asks for the same pairs as 1.
    assert_eq!(mismatch(&fit_1.path(), "0")?, None);
    let old = build_old(SCORING)?;
    assert_eq!(
        mismatch(&old.path(), "2")?.unwrap(),
        format!(
            "Note: this index was fitted on pairs sharing 1 k-mer, the search needs 2; E-values \
             are likely too high. Rebuild it, or replace the fit with {}.",
            refit(&old.path(), 2)
        )
    );
    Ok(())
}

/// The Note on an older index names the penalty and give-up margin its fit was made with, so
/// running its command leaves later searches extending the same way, with nothing to say.
#[test]
fn the_notes_command_keeps_the_scoring() -> Result<(), Box<dyn Error>> {
    let scoring = ExtensionScoring { mismatch_penalty: 1.5, xdrop: 6.0 };
    let old = build_old(scoring)?;
    let extension = "mismatch penalty 1.5, give-up margin 6";
    let log = search_log(&old.path(), &[])?;
    assert!(log.contains(extension), "{log}");
    let note = log.lines().find(|line| line.contains("Note: this index was")).expect(&log);
    run_command_in(note);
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
    calibrate(&index.path(), &["--extend-xdrop", "6"]);
    calibrate(&index.path(), &["--ka-min-shared-kmers", "1"]);
    let log = search_log(&index.path(), &[])?;
    assert!(log.contains("mismatch penalty 2, give-up margin 8"), "{log}");
    Ok(())
}

/// kmerseek 0.6.1's `calibrate` replaces a fit with one made on pairs sharing 1 k-mer, and
/// leaves the number stored for the fit it replaces. The new fit reads as made on 1: a default
/// search says so, and one that needs 1 has nothing to say.
#[test]
fn a_fit_replaced_by_0_6_1_reads_as_one() -> Result<(), Box<dyn Error>> {
    let built = build(&[])?;
    let index = ProteomeIndex::open_for_calibration(built.path())?;
    assert_eq!(index.ka_min_shared_kmers()?, [(SCORING, 2)]);
    let older = build_old(SCORING)?;
    let fit = ProteomeIndex::open_for_search(older.path())?.ka_calibration(SCORING)?.unwrap();
    index.put_ka_calibration(&fit, &[])?;
    assert_eq!(index.ka_min_shared_kmers()?, []);
    drop(index);
    let default = search_log(&built.path(), &[])?;
    let note = "Note: this index was fitted on pairs sharing 1 k-mer, the search needs 2;";
    assert!(default.contains(note), "{default}");
    let one = search_log(&built.path(), &["--min-shared-kmers", "1"])?;
    assert!(!one.contains("this index was fitted on"), "{one}");
    Ok(())
}

/// `kmerseek calibrate` gives a new margin the default on an index whose only fit is an older
/// kmerseek's. That fit counts as made on 1, so beside a fit made on 3 a third margin gets the
/// default too.
#[test]
fn an_older_fit_counts_as_one() -> Result<(), Box<dyn Error>> {
    let old = build_old(SCORING)?;
    calibrate(&old.path(), &["--extend-xdrop", "4"]);
    assert_eq!(stored_numbers(&old.path())?, [(margin(4.0), 2)]);
    calibrate(&old.path(), &["--extend-xdrop", "4", "--ka-min-shared-kmers", "3"]);
    calibrate(&old.path(), &["--extend-xdrop", "10"]);
    assert_eq!(stored_numbers(&old.path())?, [(margin(4.0), 3), (margin(10.0), 2)]);
    Ok(())
}

/// Too few pairs of ribonucleases share 200 k-mers to fit on. The messages name the flag to
/// lower, and `kmerseek calibrate` says the earlier fit is kept and how to search without it.
#[test]
fn a_refused_fit_says_what_happens_next() -> Result<(), Box<dyn Error>> {
    let index = build(&[])?;
    let refused = kmerseek()
        .args(["calibrate", "--target", index.path().to_str().unwrap()])
        .args(["--ka-min-shared-kmers", "200"])
        .assert()
        .success();
    let log = String::from_utf8(refused.get_output().stderr.clone())?;
    for message in [
        "there is no line to fit; nothing stored",
        "The index keeps its earlier fit for this penalty and give-up margin, made on pairs \
         sharing at least 2 k-mers; searches go on using it. To search without a fit, pass \
         --extend-mismatch-penalty 0, or build the index again with --ka-queries 0.",
        "A lower --ka-min-shared-kmers (now 200) counts more pairs.",
    ] {
        assert!(log.contains(message), "{log}");
    }
    assert_eq!(stored_numbers(&index.path())?, [(SCORING, 2)]);
    let without = search_log(&index.path(), &["--extend-mismatch-penalty", "0"])?;
    assert!(!without.contains("(stored in the index: "), "{without}");

    let refused = build(&["--ka-min-shared-kmers", "200"])?;
    let forgotten = "The index does not store 200 without a fit: `kmerseek calibrate` counts \
                     pairs sharing at least 2 k-mers unless given the flag again.";
    assert!(refused.log.contains(forgotten), "{}", refused.log);
    calibrate(&refused.path(), &[]);
    assert_eq!(stored_numbers(&refused.path())?, [(SCORING, 2)]);

    let unfitted = build(&["--ka-queries", "0"])?;
    let search = ["--extend-mismatch-penalty", "2", "--min-shared-kmers", "200"];
    let log = search_log(&unfitted.path(), &search)?;
    assert!(log.contains("a lower --min-shared-kmers counts more pairs"), "{log}");
    Ok(())
}

/// 25 proteins are too few for a fit at k = 19 on pairs sharing 2 k-mers. A default search then
/// keeps exact runs, which need no fit, so neither the index nor a search suggests a fit on 1.
#[test]
fn a_fit_refused_at_the_default_offers_no_lower_number() -> Result<(), Box<dyn Error>> {
    let refused = build_from(TEST_FASTA_GZ, &[])?;
    assert!(refused.log.contains("there is no line to fit; nothing stored"), "{}", refused.log);
    assert!(!refused.log.contains("A lower --ka-min-shared-kmers"), "{}", refused.log);
    assert!(!refused.log.contains("The index does not store"), "{}", refused.log);
    assert_eq!(stored_numbers(&refused.path())?, []);
    let own_fit = search_log(&refused.path(), &["--extend-mismatch-penalty", "2"])?;
    assert!(own_fit.contains("Karlin-Altschul: no fit ("), "{own_fit}");
    assert!(!own_fit.contains("a lower --min-shared-kmers"), "{own_fit}");
    Ok(())
}

/// With a mismatch penalty of 1.2, r_database is 0.458. The index warns that such E-values are
/// likely too high, and so does each search that uses the fit.
#[test]
fn a_low_r_database_is_warned_about() -> Result<(), Box<dyn Error>> {
    let warning = "WARNING: r_database 0.458 is far below 1, so E-values are likely far too high";
    let index = build(&["--extend-mismatch-penalty", "1.2"])?;
    assert!(index.log.contains(warning), "{}", index.log);
    let search = search_log(&index.path(), &[])?;
    assert!(search.contains(warning), "{search}");
    Ok(())
}

/// `kmerseek index` refuses the number when it makes no fit to use it.
#[test]
fn index_refuses_the_number_without_a_fit() -> Result<(), Box<dyn Error>> {
    let dir = tempdir()?;
    let path = |name: &str| dir.path().join(name).display().to_string();
    let (index, stats) = (path("index.db"), path("stats.csv"));
    let no_fit = [
        ("--ka-queries 0", vec!["--ka-queries", "0"]),
        ("--stats-only", vec!["--stats-only", "--kmer-stats-out", stats.as_str()]),
    ];
    for (name, flags) in no_fit {
        kmerseek()
            .args(["index", "--input", HUMAN_300, "--output", index.as_str()])
            .args(["--ka-min-shared-kmers", "3"])
            .args(flags)
            .assert()
            .failure()
            .stderr(predicate::str::contains(format!("and {name} makes none")));
    }
    Ok(())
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
/// are what the commit before it (84cda78) wrote on Linux for the 300 human proteins, by
/// `kmerseek index --ka-survival-out`, and for human BCL2 searched against that index.
#[test]
fn fit_on_one_matches_before() -> Result<(), Box<dyn Error>> {
    let out = tempdir()?;
    let (fit, hits) = (out.path().join("fit.csv"), out.path().join("hits.csv"));
    let on_1 = ["--ka-min-shared-kmers", "1", "--ka-survival-out", fit.to_str().unwrap()];
    let index = build_from(HUMAN_300, &on_1)?;
    kmerseek()
        .args(["search", "--query", TEST_BLC2_FASTA, "--target", index.path().to_str().unwrap()])
        .args(["--output", hits.to_str().unwrap()])
        .args(SETTING)
        .assert()
        .success();
    let before = |name| read_gz(&format!("tests/testdata/ka_min_shared_kmers_1/{name}.csv.gz"));
    let fit_before = before("human_300.hp_lehninger2.k19.fit")?;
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
    let hits_before = before("bcl2_vs_human_300.hp_lehninger2.k19.hits")?;
    assert_same_csv(&read_to_string(hits)?, &hits_before);
    Ok(())
}

/// The default fit of the 300 human proteins (290 different sequences), as printed by
/// `kmerseek index --input <HUMAN_300> --ksize 19 --alphabet hp_lehninger2`. Drawn in
/// `docs/images/ka_min_shared_kmers_fit_290_human_hp_lehninger2_k19.png`, right panel.
#[test]
fn the_default_fit_is_pinned() -> Result<(), Box<dyn Error>> {
    let built = build_from(HUMAN_300, &[])?;
    let fit = ProteomeIndex::open_for_search(built.path())?.ka_calibration(SCORING)?.unwrap();
    assert_eq!(fit.n_regions, 11_404);
    assert_eq!(
        (format!("{:.4}", fit.r_database), format!("{:.6}", fit.k)),
        ("0.8537".into(), "0.001545".into())
    );
    assert!(!built.log.contains("WARNING"), "{}", built.log);
    Ok(())
}

/// wwmj5 is fitted on pairs sharing 1 k-mer, by the index unless told otherwise and by a search
/// that makes its own fit, whether or not that search is given `--min-shared-kmers`. A default
/// search, which needs 2, prints a Note that asks for nothing. No message offers a fit on more
/// than 1.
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
            .args(["search", "--query", TEST_BLC2_FASTA, "--target", index.to_str().unwrap()])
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
    for given in [&[][..], &["--min-shared-kmers", "2"]] {
        let own_fit = search(&unfitted, &[&["--extend-mismatch-penalty", "2"], given].concat())?;
        assert_eq!(fitted_now(&own_fit), fitted_now(&log), "{given:?}");
        assert!(own_fit.contains("The fit counted pairs sharing at least 1 k-mer"), "{own_fit}");
    }

    let why = "fitting wwmj5 on 2 made E-values less accurate on E. coli.";
    let default = search(&fitted, &[])?;
    let note = "Note: this index was fitted on pairs sharing 1 k-mer, the default for wwmj5; the \
                search needs 2. Keep it: ";
    assert!(default.contains(&format!("{note}{why}")), "{default}");
    let one = search(&fitted, &["--min-shared-kmers", "1"])?;
    assert!(!one.contains("this index was fitted on"), "{one}");
    let three = search(&fitted, &["--min-shared-kmers", "3"])?;
    let warning = "WARNING: this index was fitted on pairs sharing at least 1 k-mer, the search \
                   needs 3; E-values are likely too high. Search with --min-shared-kmers 1, and \
                   keep the fit: ";
    assert!(three.contains(&format!("{warning}{why}")), "{three}");

    // The same fit, recorded as made on 2, as `--ka-min-shared-kmers 2` would.
    let open = ProteomeIndex::open_for_calibration(&fitted)?;
    let fit = open.ka_calibration(SCORING)?.unwrap();
    open.put_ka_calibration(&fit, &[open.ka_min_shared_kmers_entry(&fit, 2)?])?;
    drop(open);
    let default = search(&fitted, &[])?;
    assert!(!default.contains("this index was fitted on"), "{default}");
    let one = search(&fitted, &["--min-shared-kmers", "1"])?;
    let warning = one.lines().find(|line| line.contains("WARNING: this index was")).expect(&one);
    assert!(warning.contains("the search needs 1; E-values are likely too low."), "{warning}");
    assert!(warning.contains(" --ka-min-shared-kmers 1 "), "{warning}");
    assert!(warning.ends_with(why), "{warning}");
    assert!(!warning.contains("search with --min-shared-kmers"), "{warning}");

    // A search that needs 3 would warn again after the fit on 1, so its warning also says which
    // number to search with. Doing both leaves nothing to say.
    let three = search(&fitted, &["--min-shared-kmers", "3"])?;
    let warning =
        three.lines().find(|line| line.contains("WARNING: this index was")).expect(&three);
    assert!(warning.contains("the search needs 3; E-values are likely too high."), "{warning}");
    assert!(
        warning.ends_with(&format!("`, and search with --min-shared-kmers 1: {why}")),
        "{warning}"
    );
    run_command_in(warning);
    assert_eq!(stored_numbers(&fitted)?, [(SCORING, 1)]);
    let one = search(&fitted, &["--min-shared-kmers", "1"])?;
    assert!(!one.contains("this index was fitted on"), "{one}");
    Ok(())
}

/// Every alphabet but two is fitted on pairs sharing 2 k-mers. A search's own fit follows that
/// search's `--min-shared-kmers`, but for those two.
#[test]
fn two_alphabets_default_to_one() {
    let on_1: Vec<&str> = Alphabet::all()
        .iter()
        .map(|alphabet| alphabet.to_moltype())
        .filter(|name| calibration_defaults(name).min_shared_kmers == 1)
        .collect();
    assert_eq!(on_1, ["wwmj5", "funcgroups8"]);
    for (alphabet, own_fits) in
        [("hp_lehninger2", [1, 1, 2, 5]), ("wwmj5", [1; 4]), ("funcgroups8", [1; 4])]
    {
        assert_eq!([0, 1, 2, 5].map(|n| fit_min_shared_kmers(alphabet, n)), own_fits);
    }
}
