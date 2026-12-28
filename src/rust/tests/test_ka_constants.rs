//! Where K and r_database come from: the line fitted to the calibration queries' regions, or
//! the closed form when a full 4-nat fit window holds fewer than four whole raw scores.

use crate::alphabets::Alphabet;
use crate::evalue::{
    calibration_defaults, karlin_altschul_k_theory, raw_scores_in_fit, short_fit_warning,
    ConstantsSource, DecoyNull, KaCalibration, KaConstants, KaConstantsRecord,
    MIN_RAW_SCORES_IN_FIT,
};
use crate::index::{ProteomeIndex, StoredComposition};
use crate::search::{
    karlin_altschul_lambda, ExtensionScoring, KaCalibrationSettings, KaSource, ProteinSearcher,
    DEFAULT_MISMATCH_PENALTY,
};
use crate::tests::test_fixtures::{
    RIBONUCLEASES_FASTA_GZ, TEST_CED9_FASTA, TEST_DECOYS_2MER_GZ, TEST_FASTA_GZ,
};
use anyhow::Result;
use approx::{assert_abs_diff_eq, assert_relative_eq};
use assert_cmd::Command;
use predicates::prelude::*;
use std::collections::{HashMap, HashSet};
use std::path::Path;
use tempfile::tempdir;

/// Under protein20 at k = 5 no line can be fitted to the regions of these 125 proteins.
const RIBONUCLEASES: &str = RIBONUCLEASES_FASTA_GZ;

/// The `kmerseek` binary, found the way the other command-line tests find it.
fn kmerseek() -> Command {
    Command::from_std(super::test_cli::kmerseek())
}

/// `kmerseek index` on `input`, plus `extra` flags.
fn index(input: &str, out: &Path, alphabet: &str, ksize: &str, extra: &[&str]) -> Command {
    let mut cmd = kmerseek();
    cmd.args(["index", "--input", input, "--output", out.to_str().unwrap()]);
    cmd.args(["--alphabet", alphabet, "--ksize", ksize]).args(extra);
    cmd
}

/// The settings `kmerseek index` runs with, at `constants`.
fn index_settings(constants: KaConstants) -> KaCalibrationSettings {
    KaCalibrationSettings {
        scoring: ExtensionScoring::default(),
        null: DecoyNull::Database,
        reference: DecoyNull::ShuffledDipeptide,
        reference_shuffles: 1,
        n_queries: 200,
        seed: 1,
        constants,
    }
}

/// The log of `kmerseek search` for CED-9 in `db`, plus `extra` flags.
fn search_log(db: &Path, extra: &[&str]) -> Result<String> {
    let mut cmd = kmerseek();
    cmd.args(["search", "--query", TEST_CED9_FASTA, "--target", db.to_str().unwrap()]);
    let output = cmd.args(extra).output()?;
    let log = String::from_utf8(output.stderr)?;
    assert!(output.status.success(), "{log}");
    Ok(log)
}

fn stored_fit(path: &Path) -> Result<(KaCalibration, KaConstantsRecord)> {
    let index = ProteomeIndex::open_for_search(path)?;
    let fit = index.ka_calibration(ExtensionScoring::default())?.expect("a stored fit");
    let constants = index.ka_constants(&fit)?;
    Ok((fit, constants))
}

/// (lambda, closed-form K, raw scores in a full fit window) at chance match rate `u`.
fn closed_form(u: f64) -> (f64, f64, f64) {
    let lambda = karlin_altschul_lambda(u, DEFAULT_MISMATCH_PENALTY);
    let k = karlin_altschul_k_theory(u, DEFAULT_MISMATCH_PENALTY).expect("a positive lambda");
    (lambda, k, raw_scores_in_fit(lambda))
}

/// Two equal classes: lambda is ln of the golden ratio, 0.4812, and 4 nats hold 8.3 raw scores.
#[test]
fn closed_form_at_half() {
    let (lambda, k, n_scores) = closed_form(0.5);
    assert_abs_diff_eq!(lambda, 0.4812, epsilon = 1e-3);
    // With e^lambda = 1.6180: (0.5 x 1.6180 - 2 x 0.5 x 1.6180^-2) x (1 - 1 / 1.6180)
    // = (0.8090 - 0.3820) x 0.3820.
    assert_abs_diff_eq!(k, 0.1631, epsilon = 1e-3);
    // 4 / 0.481212 = 8.3123.
    assert_abs_diff_eq!(n_scores, 8.3123, epsilon = 1e-3);
}

/// The chance match rate of protein20 on E. coli: one raw score is worth 2.79 nats, so 4 nats
/// hold 1.43 of them.
#[test]
fn closed_form_at_protein20() {
    let (lambda, k, n_scores) = closed_form(0.0612);
    assert_abs_diff_eq!(lambda, 2.790, epsilon = 1e-3);
    // With e^lambda = 16.283: (0.0612 x 16.283 - 2 x 0.9388 x 16.283^-2) x (1 - 1 / 16.283)
    // = (0.9965 - 0.0071) x 0.9386.
    assert_abs_diff_eq!(k, 0.9286, epsilon = 1e-3);
    // 4 / 2.79 = 1.434.
    assert_abs_diff_eq!(n_scores, 1.434, epsilon = 1e-3);
}

/// `auto` changes path where 4 nats hold exactly four raw scores, lambda 1, which is
/// u = (1 - e^-2) / (e - e^-2) = 0.3348. The other two choices do not look at the count.
#[test]
fn auto_path_by_count() {
    let e = std::f64::consts::E;
    let border = (1.0 - (-2f64).exp()) / (e - (-2f64).exp());
    assert_abs_diff_eq!(border, 0.3348, epsilon = 1e-4);
    assert_abs_diff_eq!(closed_form(border).2, MIN_RAW_SCORES_IN_FIT, epsilon = 1e-9);
    for (u, closed) in [(0.33, true), (0.34, false)] {
        let n_scores = closed_form(u).2;
        assert_eq!(KaConstants::Auto.wants_closed_form(n_scores), closed, "u {u}: {n_scores}");
        assert!(!KaConstants::Fitted.wants_closed_form(n_scores));
        assert!(KaConstants::ClosedForm.wants_closed_form(n_scores));
    }
    assert_eq!(calibration_defaults("an alphabet nobody listed").constants, KaConstants::Auto);
}

/// Seven alphabets keep the line although it spans few raw scores: for five the closed form
/// fails the control on random proteins, and for sdm12 and dayhoff6 the line
/// reads closer to 1 on E. coli.
/// Every other alphabet kmerseek has gets the general rule. An alias resolves first.
#[test]
fn alphabets_that_keep_the_line() {
    let fitted = [
        "sdm12",
        "funcgroups8",
        "dayhoff6",
        "aro_hyd_arg_chg_pol5",
        "wwmj5",
        "aro_hyd_chg_pol4",
        "polarity4",
    ];
    let names: Vec<&str> = Alphabet::all().iter().map(|a| a.to_moltype()).collect();
    assert_eq!(names.len(), 24);
    assert!(fitted.iter().all(|alphabet| names.contains(alphabet)));
    for alphabet in names {
        let expected =
            if fitted.contains(&alphabet) { KaConstants::Fitted } else { KaConstants::Auto };
        assert_eq!(calibration_defaults(alphabet).constants, expected, "{alphabet}");
    }
    assert_eq!(calibration_defaults("dayhoff").constants, KaConstants::Fitted);
}

/// A count just under the limit prints as 3.9, never as "4.0 ... fewer than 4".
#[test]
fn log_rounds_the_count_down() {
    let record = KaConstantsRecord {
        scoring: ExtensionScoring::default(),
        constants_source: ConstantsSource::ClosedForm,
        n_raw_scores_in_fit: 3.99,
    };
    assert_eq!(
        record.to_string(),
        "closed form (3.9 raw scores in a full 4-nat fit window, fewer than 4)"
    );
}

/// No line can be fitted to 125 ribonucleases under protein20 at k = 5, and the index still
/// stores a calibration: K from the composition and r_database 1. The index log and the search
/// log say so.
#[test]
fn closed_form_stored_when_fit_fails() -> Result<()> {
    let dir = tempdir()?;
    let fitted = dir.path().join("fitted.db");
    index(RIBONUCLEASES, &fitted, "protein20", "5", &["--ka-constants", "fitted"])
        .assert()
        .success()
        .stderr(predicate::str::contains("no K or r_database stored"));
    assert_eq!(ProteomeIndex::open_for_search(&fitted)?.ka_calibrations()?, Vec::new());

    let auto = dir.path().join("auto.db");
    index(RIBONUCLEASES, &auto, "protein20", "5", &[]).assert().success();
    let (fit, constants) = stored_fit(&auto)?;
    assert_eq!(fit.r_database, 1.0);
    assert_eq!(Some(fit.k), karlin_altschul_k_theory(fit.match_probability, 2.0));
    assert_eq!(constants.constants_source, ConstantsSource::ClosedForm);
    assert_eq!(constants.n_raw_scores_in_fit, 4.0 / fit.lambda_analytic);
    assert_eq!((fit.n_fit_points(), fit.bend_score), (0, None));
    assert_eq!((fit.rms_residual, fit.reference_lambda), (0.0, None));
    // The regions are kept although no line goes through them.
    assert_eq!(fit.survival[0].1, fit.n_regions as u64);
    assert_eq!(short_fit_warning(&fit, constants.constants_source), None);

    // Asking for the line afterwards cannot fit one either, and says what a search will use.
    let refit = kmerseek()
        .args(["calibrate", "--target", auto.to_str().unwrap(), "--ka-constants", "fitted"])
        .output()?;
    let log = String::from_utf8(refit.stderr)?;
    assert!(refit.status.success());
    assert!(log.contains("no K or r_database stored"));
    assert!(log.contains("The index keeps the calibration it already had"));
    assert!(log.contains(&constants.log_line(fit.ka_params(constants.constants_source))));
    assert!(!log.contains("A search keeps regions as exact runs"));
    assert_eq!(stored_fit(&auto)?, (fit, constants));
    Ok(())
}

/// The index log and the search log name the path taken and why.
#[test]
fn log_names_the_path() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("auto.db");
    let index_log = index(RIBONUCLEASES, &db, "protein20", "5", &[]).output()?.stderr;
    let index_log = String::from_utf8(index_log)?;
    let (fit, constants) = stored_fit(&db)?;
    let line = format!(
        "K and r_database: closed form (1.4 raw scores in a full 4-nat fit window, fewer than 4): \
         K {:.4}, r_database 1\n",
        fit.k
    );
    assert_eq!(
        format!("{}\n", constants.log_line(fit.ka_params(constants.constants_source))),
        line
    );
    assert!(index_log.contains(&line), "{index_log}");
    assert!(!index_log.contains("WARNING"), "{index_log}");
    assert!(index_log.contains("No line could be fitted to these regions"), "{index_log}");
    // The 125 entries hold 121 different sequences.
    assert!(index_log.contains("computed now: 121 database queries, "), "{index_log}");
    assert!(!index_log.contains("fitted now"), "{index_log}");
    let search = |extra: &[&str]| {
        let mut cmd = kmerseek();
        cmd.args(["search", "--query", TEST_CED9_FASTA, "--target", db.to_str().unwrap()]);
        cmd.args(extra).assert()
    };
    // The search log has K and r_database on the line above, so it does not repeat them.
    search(&[])
        .success()
        .stderr(predicate::str::contains(format!(
            "  Karlin-Altschul: K {:.4}, r_database 1.000",
            fit.k
        )))
        .stderr(predicate::str::contains(format!("  K and r_database: {constants}\n")));
    // The choice is made when the index is calibrated, not when it is searched.
    search(&["--ka-constants", "auto"])
        .failure()
        .stderr(predicate::str::contains("unexpected argument '--ka-constants'"));

    let hp = dir.path().join("hp.db");
    index(TEST_FASTA_GZ, &hp, "hp_lehninger2", "12", &[]).assert().success().stderr(
        predicate::str::contains(
            "K and r_database: fitted (8.3 raw scores in a full 4-nat fit window)\n",
        ),
    );
    Ok(())
}

/// A fit stored without a `ka_constants_source` entry, as kmerseek 0.6.1 stores it, reads as a
/// fitted line with its own K and r_database.
#[test]
fn old_index_reads_as_fitted() -> Result<()> {
    let dir = tempdir()?;
    let path = dir.path().join("old.db");
    let index = ProteomeIndex::new(&path, 12, 1, "hp_lehninger2", true)?;
    index.process_fasta(TEST_FASTA_GZ, 0, 1000)?;
    let mut searcher = ProteinSearcher::new(index)?;
    let fit = searcher.calibrate_ka(index_settings(KaConstants::Auto))?.fitted.expect("a fit");
    searcher.index().put_ka_calibration(&fit, &[])?;
    drop(searcher);

    let (read, constants) = stored_fit(&path)?;
    assert_eq!(read, fit);
    assert_eq!(constants, KaConstantsRecord::fitted(&fit));
    assert_eq!(constants.constants_source, ConstantsSource::Fitted);
    let mut searcher = ProteinSearcher::load(&path)?;
    let (ka, source) = searcher.resolve_ka(None, index_settings(KaConstants::Auto))?;
    assert_eq!(ka, Some(fit.ka_params(ConstantsSource::Fitted)));
    assert_eq!(source, KaSource::Index(Box::new(fit), constants));
    Ok(())
}

/// Each fit has its own record: a closed-form one stays closed form when a fit for another
/// give-up margin is stored beside it, and turns into a fitted line when kmerseek 0.6.1, which
/// does not write the record, replaces the fit.
#[test]
fn each_fit_keeps_its_own_constants_source() -> Result<()> {
    let dir = tempdir()?;
    let path = dir.path().join("two.db");
    index(TEST_FASTA_GZ, &path, "hp_lehninger2", "12", &["--ka-constants", "closed-form"])
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "K and r_database: closed form (8.3 raw scores in a full 4-nat fit window): \
             K 0.1631, r_database 1\n",
        ))
        .stderr(predicate::str::contains("  The fitted line, not used: K 0.0"));
    kmerseek()
        .args(["calibrate", "--target", path.to_str().unwrap(), "--extend-xdrop", "6"])
        .args(["--ka-constants", "fitted"])
        .assert()
        .success()
        .stderr(predicate::str::contains("K and r_database: fitted (8.3 raw scores"));
    let index = ProteomeIndex::open_for_calibration(&path)?;
    let sources = |index: &ProteomeIndex| -> Result<Vec<(f64, ConstantsSource)>> {
        let mut out = Vec::new();
        for fit in index.ka_calibrations()? {
            out.push((fit.scoring.xdrop, index.ka_constants(&fit)?.constants_source));
        }
        Ok(out)
    };
    let (closed, fitted) = (ConstantsSource::ClosedForm, ConstantsSource::Fitted);
    assert_eq!(sources(&index)?, [(8.0, closed), (6.0, fitted)]);

    // What 0.6.1's `calibrate` leaves: a fitted line in place of the closed form, and the old
    // record.
    let mut line = index.ka_calibration(ExtensionScoring::default())?.expect("a fit");
    line.r_database = 0.85;
    index.put_ka_calibration(&line, &[])?;
    assert_eq!(sources(&index)?, [(6.0, fitted), (8.0, fitted)]);
    Ok(())
}

/// The closed form needs a whole-number penalty. Asked for at 1.5, the fitted line is kept and
/// the log says why.
#[test]
fn closed_form_at_a_fractional_penalty_keeps_the_fit() -> Result<()> {
    let dir = tempdir()?;
    let path = dir.path().join("fractional.db");
    let flags = ["--ka-constants", "closed-form", "--extend-mismatch-penalty", "1.5"];
    index(TEST_FASTA_GZ, &path, "hp_lehninger2", "12", &flags)
        .assert()
        .success()
        .stderr(predicate::str::contains(
            "WARNING: K has no closed form at mismatch penalty 1.5 and match probability 0.500",
        ))
        .stderr(predicate::str::contains("K and r_database: fitted ("));
    Ok(())
}

/// K is computed from the composition of every stored residue, not of the 200 proteins the
/// calibration samples, so `--ka-seed` does not change it. 500 shuffled BCL-2-like proteins.
#[test]
fn closed_form_uses_the_whole_database() -> Result<()> {
    let dir = tempdir()?;
    let mut ks = Vec::new();
    for seed in ["1", "2"] {
        let db = dir.path().join(seed);
        index(TEST_DECOYS_2MER_GZ, &db, "protein20", "5", &["--ka-seed", seed]).assert().success();
        let index = ProteomeIndex::open_for_search(&db)?;
        let StoredComposition::Shares(shares) = index.class_composition() else {
            panic!("no composition")
        };
        let u: f64 = shares.iter().map(|share| share * share).sum();
        let (fit, _) = stored_fit(&db)?;
        assert_eq!(fit.match_probability, u);
        ks.push(fit.k);
    }
    assert_eq!(ks[0], ks[1]);
    Ok(())
}

/// A search at a penalty the index has no fit for makes the choice the index was built with.
/// The closed form needs no calibration search, so `--ka-queries 0` does not rule it out.
#[test]
fn search_at_another_penalty_follows_the_index() -> Result<()> {
    let dir = tempdir()?;
    let at_3 = ["--extend-mismatch-penalty", "3", "--ka-queries", "0"];
    let protein = dir.path().join("protein20.db");
    index(RIBONUCLEASES, &protein, "protein20", "5", &[]).assert().success();
    let log = search_log(&protein, &at_3)?;
    assert!(
        log.contains("(computed now: no calibration search needed; closed-form lambda"),
        "{log}"
    );

    let closed = dir.path().join("closed.db");
    index(TEST_FASTA_GZ, &closed, "hp_lehninger2", "12", &["--ka-constants", "closed-form"])
        .assert()
        .success();
    assert!(search_log(&closed, &at_3)?.contains("K and r_database: closed form ("));

    let auto = dir.path().join("auto.db");
    index(TEST_FASTA_GZ, &auto, "hp_lehninger2", "12", &[]).assert().success();
    assert!(search_log(&auto, &at_3)?.contains("--ka-queries 0 forbids fitting one now"));
    Ok(())
}

/// `kmerseek index --ka-queries 0` and `--stats-only` store no constants, so a choice between
/// them is refused before anything is written.
#[test]
fn ka_constants_refused_where_nothing_is_stored() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("refused.db");
    let choice = ["--ka-constants", "closed-form"];
    index(TEST_FASTA_GZ, &db, "protein20", "5", &[&choice[..], &["--ka-queries", "0"]].concat())
        .assert()
        .failure()
        .stderr(predicate::str::contains("so --ka-constants would do nothing"));
    let stats = dir.path().join("stats.csv");
    let stats = ["--stats-only", "--kmer-stats-out", stats.to_str().unwrap()];
    index(TEST_FASTA_GZ, &db, "protein20", "5", &[&choice[..], &stats].concat())
        .assert()
        .failure()
        .stderr(predicate::str::contains("cannot be used with"));
    assert!(!db.exists());
    Ok(())
}

/// Storing constants from the other source says what they replace.
#[test]
fn calibrate_says_when_the_source_changes() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("hp.db");
    index(TEST_FASTA_GZ, &db, "hp_lehninger2", "12", &["--ka-constants", "closed-form"])
        .assert()
        .success();
    let calibrate = |extra: &[&str]| {
        let mut cmd = kmerseek();
        cmd.args(["calibrate", "--target", db.to_str().unwrap()]).args(extra).assert().success()
    };
    let note = "NOTE: this replaces constants from the other source, K 0.1631 and r_database 1.000";
    let quiet = || predicate::str::contains("NOTE: this replaces").not();
    // Without the flag `calibrate` makes the choice the index remembers.
    calibrate(&[]).stderr(quiet()).stderr(predicate::str::contains("closed form (8.3 raw"));
    calibrate(&["--ka-constants", "fitted"]).stderr(predicate::str::contains(note));
    calibrate(&[]).stderr(quiet()).stderr(predicate::str::contains("fitted (8.3 raw"));
    Ok(())
}

/// `--ka-constants fitted` is remembered although no line can be fitted: neither a search at
/// another penalty nor `calibrate` falls back to the closed form, which `auto` would take. The
/// log says that no survival curve was written.
#[test]
fn refused_line_keeps_the_choice() -> Result<()> {
    let dir = tempdir()?;
    let (db, csv) = (dir.path().join("p.db"), dir.path().join("fit.csv"));
    let flags = ["--ka-constants", "fitted", "--ka-survival-out", csv.to_str().unwrap()];
    index(RIBONUCLEASES, &db, "protein20", "5", &flags)
        .assert()
        .success()
        .stderr(predicate::str::contains("A search keeps regions as exact runs."))
        .stderr(predicate::str::contains("fit.csv was not written"));
    assert!(!csv.exists());
    let log = search_log(&db, &["--extend-mismatch-penalty", "3", "--ka-queries", "0"])?;
    assert!(log.contains("--ka-queries 0 forbids fitting one now"), "{log}");
    let mut calibrate = kmerseek();
    calibrate.args(["calibrate", "--target", db.to_str().unwrap()]);
    calibrate.assert().success().stderr(predicate::str::contains("no K or r_database stored"));
    Ok(())
}

/// A line refused at one give-up margin leaves the constants stored for another, and a default
/// search uses those, so the log names them.
#[test]
fn refused_line_names_the_other_stored_constants() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("p.db");
    index(RIBONUCLEASES, &db, "protein20", "5", &[]).assert().success();
    let mut calibrate = kmerseek();
    calibrate.args(["calibrate", "--target", db.to_str().unwrap(), "--extend-xdrop", "6"]);
    calibrate
        .args(["--ka-constants", "fitted"])
        .assert()
        .success()
        .stderr(predicate::str::contains("A search keeps regions as exact runs").not())
        .stderr(predicate::str::contains(
            "The index still holds constants for mismatch penalty 2, give-up margin 8. A search \
             with neither --extend-mismatch-penalty nor --extend-xdrop uses those for mismatch \
             penalty 2, give-up margin 8.",
        ));
    let log = search_log(&db, &[])?;
    assert!(log.contains("Seed extension: mismatch penalty 2, give-up margin 8"), "{log}");
    Ok(())
}

/// `calibrate` prints a line when it changes the choice the index remembers, also when no line
/// can be fitted, and none when the choice stays the same.
#[test]
fn calibrate_says_when_the_choice_changes() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("p.db");
    let remembers = "The index now remembers --ka-constants";
    index(RIBONUCLEASES, &db, "protein20", "5", &[])
        .assert()
        .success()
        .stderr(predicate::str::contains(remembers).not());
    let calibrate = |extra: &[&str]| {
        let mut cmd = kmerseek();
        cmd.args(["calibrate", "--target", db.to_str().unwrap(), "--extend-xdrop", "6"]);
        cmd.args(extra).assert().success()
    };
    calibrate(&["--ka-constants", "fitted"])
        .stderr(predicate::str::contains(format!("{remembers} fitted (was auto) for ")))
        .stderr(predicate::str::contains("no K or r_database stored"));
    calibrate(&[]).stderr(predicate::str::contains(remembers).not());

    let chosen = dir.path().join("chosen.db");
    index(RIBONUCLEASES, &chosen, "protein20", "5", &["--ka-constants", "fitted"])
        .assert()
        .success()
        .stderr(predicate::str::contains(format!("{remembers} fitted (the default is auto) for ")));
    Ok(())
}

/// With fits from both sources in one index, a search at a third penalty makes the choice given
/// last.
#[test]
fn mixed_fits_follow_the_last_choice() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("hp.db");
    index(TEST_FASTA_GZ, &db, "hp_lehninger2", "12", &["--ka-constants", "fitted"])
        .assert()
        .success();
    let mut calibrate = kmerseek();
    calibrate.args(["calibrate", "--target", db.to_str().unwrap(), "--extend-xdrop", "6"]);
    calibrate.args(["--ka-constants", "closed-form"]).assert().success();
    let log = search_log(&db, &["--extend-mismatch-penalty", "3", "--ka-queries", "0"])?;
    assert!(log.contains("K and r_database: closed form ("), "{log}");
    Ok(())
}

/// The closed form was measured with one `--pr-same-from` rule; another gets a note.
#[test]
fn closed_form_notes_another_pr_same_rule() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("p.db");
    let note = "NOTE: the closed form was measured only with --pr-same-from region-length-scaled";
    index(RIBONUCLEASES, &db, "protein20", "5", &[])
        .assert()
        .success()
        .stderr(predicate::str::contains(note).not());
    assert!(!search_log(&db, &[])?.contains(note));
    assert!(search_log(&db, &["--pr-same-from", "pair"])?.contains(&format!("{note}, not pair")));
    Ok(())
}

/// The closed form does not know how many regions `--scaled` misses; both logs warn.
#[test]
fn closed_form_warns_above_scaled_1() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("scaled.db");
    let warning = "WARNING: this index keeps 1 k-mer in 5 (--scaled 5)";
    index(RIBONUCLEASES, &db, "protein20", "5", &["--scaled", "5"])
        .assert()
        .success()
        .stderr(predicate::str::contains(warning));
    assert!(search_log(&db, &[])?.contains(warning));
    Ok(())
}

/// With no line to draw, the survival CSV still holds the regions counted, no bin is marked
/// as fitted, and the last column names the closed form.
#[test]
fn survival_csv_keeps_the_counts_without_a_line() -> Result<()> {
    let dir = tempdir()?;
    let (db, csv) = (dir.path().join("p.db"), dir.path().join("fit.csv"));
    let out = ["--ka-survival-out", csv.to_str().unwrap()];
    index(RIBONUCLEASES, &db, "protein20", "5", &out).assert().success();
    let (fit, _) = stored_fit(&db)?;
    let mut reader = csv::Reader::from_path(&csv)?;
    let headers = reader.headers()?.clone();
    let at = |name: &str| headers.iter().position(|h| h == name).expect("a column");
    assert_eq!(at("constants_source"), headers.len() - 1);
    let rows: Vec<csv::StringRecord> = reader.records().collect::<Result<_, _>>()?;
    assert_eq!(rows.len(), fit.survival.len());
    assert_eq!(rows[0][at("n_regions_at_least")], fit.n_regions.to_string());
    assert!(rows.iter().all(|r| &r[at("in_fit")] == "false"));
    assert!(rows.iter().all(|r| &r[at("constants_source")] == "closed-form"));
    Ok(())
}

/// The rows of `kmerseek search` for the ribonucleases against `db`, by column name.
fn search_rows(db: &Path, out: &Path, extra: &[&str]) -> Result<Vec<HashMap<String, String>>> {
    let mut cmd = kmerseek();
    cmd.args(["search", "--query", RIBONUCLEASES, "--target", db.to_str().unwrap()]);
    cmd.args(["--output", out.to_str().unwrap()]).args(extra).assert().success();
    Ok(csv::Reader::from_path(out)?.deserialize().collect::<Result<_, _>>()?)
}

/// With the closed form `region_evalue` is `region_ka_evalue` times (1 - e^-lambda) / lambda at
/// the row's own lambda, and says `ka_step`. The bit score and `region_ka_evalue` keep the plain
/// value. A fitted line, or the same K given by hand, is not corrected and says `ka`.
#[test]
fn closed_form_evalue_is_corrected_for_whole_scores() -> Result<()> {
    let dir = tempdir()?;
    let (db, out) = (dir.path().join("p.db"), dir.path().join("hits.csv"));
    index(RIBONUCLEASES, &db, "protein20", "5", &[]).assert().success();
    let number = |row: &HashMap<String, String>, column: &str| row[column].parse::<f64>().unwrap();
    let everything = ["--max-evalue", "inf"];
    let rows = search_rows(&db, &out, &everything)?;
    // At penalty 3 the index stores no constants, so the closed form is computed at search time.
    let at_3 = ["--max-evalue", "inf", "--extend-mismatch-penalty", "3", "--ka-queries", "0"];
    for (penalty, rows) in [(2.0, &rows), (3.0, &search_rows(&db, &out, &at_3)?)] {
        assert!(rows.iter().all(|r| r["region_evalue_source"] == "ka_step"), "penalty {penalty}");
        for row in rows {
            let lambda = karlin_altschul_lambda(number(row, "region_pr_same"), penalty);
            let by_hand = number(row, "region_ka_evalue") * (1.0 - (-lambda).exp()) / lambda;
            assert_relative_eq!(number(row, "region_evalue"), by_hand, max_relative = 1e-9);
        }
    }

    // The K the log prints has 4 digits, so take it from the index.
    let k = stored_fit(&db)?.0.k.to_string();
    let given = search_rows(&db, &out, &["--max-evalue", "inf", "--ka-k", &k])?;
    assert_eq!(given.len(), rows.len());
    let sum = |rows: &[HashMap<String, String>], c: &str| -> f64 {
        rows.iter().map(|r| number(r, c)).sum()
    };
    for column in ["region_ka_bits", "region_ka_evalue"] {
        assert_relative_eq!(sum(&given, column), sum(&rows, column), max_relative = 1e-9);
    }
    for row in &given {
        assert_eq!(row["region_evalue_source"], "ka");
        assert_eq!(row["region_evalue"], row["region_ka_evalue"]);
    }

    let hp = dir.path().join("hp.db");
    index(RIBONUCLEASES, &hp, "hp_lehninger2", "12", &[]).assert().success();
    assert_eq!(stored_fit(&hp)?.1.constants_source, ConstantsSource::Fitted);
    let line = search_rows(&hp, &out, &everything)?;
    assert!(line.iter().any(|r| r["region_evalue_source"] == "ka"));
    assert!(line.iter().all(|r| r["region_evalue_source"] != "ka_step"));
    Ok(())
}

/// `--max-evalue` cuts on the corrected value: at the lowest plain E-value of a pair, times a
/// little over the factor, the pair is kept although its plain E-value is above the cut.
#[test]
fn max_evalue_cuts_on_the_corrected_evalue() -> Result<()> {
    let dir = tempdir()?;
    let (db, out) = (dir.path().join("p.db"), dir.path().join("hits.csv"));
    index(RIBONUCLEASES, &db, "protein20", "5", &[]).assert().success();
    let mut lowest: HashMap<(String, String), (f64, f64)> = HashMap::new();
    for row in search_rows(&db, &out, &["--max-evalue", "inf"])? {
        let pair = (row["query_name"].clone(), row["target_name"].clone());
        let (e, plain) = (row["region_evalue"].parse()?, row["region_ka_evalue"].parse()?);
        let best = lowest.entry(pair).or_insert((e, plain));
        if e < best.0 {
            *best = (e, plain);
        }
    }
    let kept: HashSet<(String, String)> = search_rows(&db, &out, &["--max-evalue", "1"])?
        .into_iter()
        .map(|mut r| (r.remove("query_name").unwrap(), r.remove("target_name").unwrap()))
        .collect();
    let by_hand: HashSet<_> =
        lowest.iter().filter(|(_, (e, _))| *e <= 1.0).map(|(pair, _)| pair.clone()).collect();
    assert_eq!(kept, by_hand);
    let between = lowest.values().filter(|(e, plain)| *e <= 1.0 && *plain > 1.0).count();
    println!("{} pairs kept, {between} of them only with the correction", kept.len());
    assert!(between > 0);
    Ok(())
}

/// A default protein20 index now holds constants, so a default search extends its regions.
/// kmerseek 0.6.1 stored none here and searched with exact runs, which
/// `--extend-mismatch-penalty 0` still does.
#[test]
fn default_protein20_search_extends() -> Result<()> {
    let dir = tempdir()?;
    let db = dir.path().join("p.db");
    index(RIBONUCLEASES, &db, "protein20", "5", &[]).assert().success();
    let log = search_log(&db, &[])?;
    assert!(log.contains("Seed extension: mismatch penalty 2, give-up margin 8"), "{log}");
    let log = search_log(&db, &["--extend-mismatch-penalty", "0"])?;
    assert!(log.contains("Seed extension: off (regions are exact runs)"), "{log}");
    Ok(())
}
