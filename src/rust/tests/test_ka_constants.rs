//! Where K and r_database come from: the line fitted to the calibration queries' regions, or
//! the closed form when the fitted range holds fewer than four whole raw scores.

use crate::evalue::{
    calibration_defaults, karlin_altschul_k_theory, raw_scores_in_fit, short_fit_warning,
    ConstantsSource, DecoyNull, KaArea, KaCalibration, KaConstants, KaConstantsRecord,
    MIN_RAW_SCORES_IN_FIT,
};
use crate::index::ProteomeIndex;
use crate::search::{
    karlin_altschul_lambda, ExtensionScoring, KaCalibrationSettings, KaSource, ProteinSearcher,
    DEFAULT_MISMATCH_PENALTY,
};
use crate::tests::test_fixtures::{TEST_CED9_FASTA, TEST_FASTA_GZ};
use anyhow::Result;
use approx::assert_abs_diff_eq;
use assert_cmd::Command;
use predicates::prelude::*;
use std::path::Path;
use tempfile::tempdir;

/// 125 ribonucleases. Under protein20 at k = 5 no line can be fitted to their regions.
const RIBONUCLEASES: &str =
    "tests/testdata/fasta/ribonuclease_125_entries_uniprotkb_2026_09_17.fasta.gz";

fn kmerseek() -> Command {
    Command::cargo_bin("kmerseek").unwrap()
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
        area: KaArea::Residues,
        fit_from: crate::evalue::FitFrom::default(),
    }
}

fn stored_fit(path: &Path) -> Result<(KaCalibration, KaConstantsRecord)> {
    let index = ProteomeIndex::open_for_search(path)?;
    let fit = index.ka_calibration(ExtensionScoring::default())?.expect("a stored fit");
    let constants = index.ka_constants(&fit)?;
    Ok((fit, constants))
}

/// (lambda, closed-form K, raw scores in the fitted range) at chance match rate `u`.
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

/// The alphabets measured to do better with the line keep it although it spans few raw scores;
/// every other name, protein20 included, gets the general rule. An alias resolves first.
#[test]
fn alphabets_that_keep_the_line() {
    let fitted = [
        "polarity4",
        "aro_hyd_chg_pol4",
        "aro_hyd_arg_chg_pol5",
        "wwmj5",
        "dayhoff6",
        "funcgroups8",
        "sdm12",
        "dayhoff",
    ];
    for alphabet in fitted {
        assert_eq!(calibration_defaults(alphabet).constants, KaConstants::Fitted, "{alphabet}");
    }
    for alphabet in ["protein20", "hp_lehninger2", "gbmr4", "mmseqs12", "massspec18"] {
        assert_eq!(calibration_defaults(alphabet).constants, KaConstants::Auto, "{alphabet}");
    }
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
        .stderr(predicate::str::contains("nothing stored"));
    assert_eq!(ProteomeIndex::open_for_search(&fitted)?.ka_calibrations()?, Vec::new());

    let auto = dir.path().join("auto.db");
    index(RIBONUCLEASES, &auto, "protein20", "5", &[]).assert().success();
    let (fit, constants) = stored_fit(&auto)?;
    println!("{fit:?}\n{constants:?}");
    assert_eq!(fit.r_database, 1.0);
    assert_eq!(Some(fit.k), karlin_altschul_k_theory(fit.match_probability, 2.0));
    assert_eq!(constants.constants_source, ConstantsSource::ClosedForm);
    assert_eq!(constants.n_raw_scores_in_fit, 4.0 / fit.lambda_analytic);
    assert_eq!((fit.score_lo, fit.score_hi, fit.bend_score), (0, 0, None));
    assert_eq!((fit.rms_residual, fit.reference_lambda), (0.0, None));
    assert_eq!((fit.survival.len(), fit.reference_survival.len()), (0, 0));
    assert_eq!(short_fit_warning(&fit, constants.constants_source), None);

    // Asking for the line afterwards cannot fit one either, and says what a search will use.
    let refit = kmerseek()
        .args(["calibrate", "--target", auto.to_str().unwrap(), "--ka-constants", "fitted"])
        .output()?;
    let log = String::from_utf8(refit.stderr)?;
    println!("{log}");
    assert!(refit.status.success());
    assert!(log.contains("nothing stored"));
    assert!(log.contains("The index keeps the calibration it already had"));
    assert!(log.contains(&constants.log_line(fit.ka_params())));
    assert!(!log.contains("A search will have to fit its own"));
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
        "K and r_database: closed form (1.4 raw scores in the fitted range, fewer than 4): \
         K {:.4}, r_database 1\n",
        fit.k
    );
    assert_eq!(format!("{}\n", constants.log_line(fit.ka_params())), line);
    assert!(index_log.contains(&line), "{index_log}");
    assert!(!index_log.contains("WARNING"), "{index_log}");
    let search = |extra: &[&str]| {
        let mut cmd = kmerseek();
        cmd.args(["search", "--query", TEST_CED9_FASTA, "--target", db.to_str().unwrap()]);
        cmd.args(extra).assert()
    };
    search(&[]).success().stderr(predicate::str::contains(&line));
    // A fit stored in the index is used as it is: the option is for a fit the search makes.
    search(&["--ka-constants", "fitted"]).success().stderr(predicate::str::contains(&line));

    let hp = dir.path().join("hp.db");
    index(TEST_FASTA_GZ, &hp, "hp_lehninger2", "12", &[]).assert().success().stderr(
        predicate::str::contains("K and r_database: fitted (8.3 raw scores in the fitted range)\n"),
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
    assert_eq!(ka, Some(fit.ka_params()));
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
            "K and r_database: closed form (8.3 raw scores in the fitted range): K 0.1631, \
             r_database 1\n",
        ));
    kmerseek()
        .args(["calibrate", "--target", path.to_str().unwrap(), "--extend-xdrop", "6"])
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

/// Counting only the places where a region fits changes the fitted line's K, but not the closed
/// form's: its K comes from the composition and r_database stays 1. The mean region lengths are
/// stored either way, since the search counts places with them.
#[test]
fn closed_form_k_does_not_depend_on_the_count_of_places() -> Result<()> {
    let dir = tempdir()?;
    let fit_of = |constants: &str, area: &str| -> Result<(KaCalibration, bool)> {
        let out = dir.path().join(format!("{constants}.{area}.rocksdb"));
        let flags = ["--ka-constants", constants, "--ka-area", area];
        index(TEST_FASTA_GZ, &out, "hp_lehninger2", "10", &flags).assert().success();
        let (fit, _) = stored_fit(&out)?;
        let has_lengths = ProteomeIndex::open_for_search(&out)?.ka_ell_table(&fit)?.is_some();
        Ok((fit, has_lengths))
    };
    let (closed, closed_lengths) = fit_of("closed-form", "residues")?;
    let (closed_by_length, by_length_lengths) = fit_of("closed-form", "score-length")?;
    assert_eq!((closed_lengths, by_length_lengths), (false, true));
    assert_eq!((closed_by_length.k, closed_by_length.r_database), (closed.k, 1.0));
    let (fitted, _) = fit_of("fitted", "residues")?;
    let (fitted_by_length, _) = fit_of("fitted", "score-length")?;
    assert_ne!(fitted_by_length.k, fitted.k);
    Ok(())
}

/// A search that makes its own fit takes `--ka-constants`: under protein20 the default is the
/// closed form, and `fitted` asks for the line.
#[test]
fn search_takes_ka_constants_for_its_own_fit() -> Result<()> {
    let dir = tempdir()?;
    let out = dir.path().join("p20.rocksdb");
    index(TEST_FASTA_GZ, &out, "protein20", "5", &["--ka-queries", "0"]).assert().success();
    for (flags, line) in [
        (&[][..], "K and r_database: closed form"),
        (&["--ka-constants", "closed-form"][..], "K and r_database: closed form"),
        (&["--ka-constants", "fitted"][..], "Karlin-Altschul: no fit"),
    ] {
        let mut cmd = kmerseek();
        cmd.args(["search", "--query", TEST_CED9_FASTA, "--target", out.to_str().unwrap()]);
        cmd.args(["--extend-mismatch-penalty", "2", "--extend-xdrop", "8"]).args(flags);
        cmd.args(["--output", dir.path().join("hits.csv").to_str().unwrap()]);
        let output = cmd.assert().success().get_output().stderr.clone();
        let log = String::from_utf8(output)?;
        println!("{flags:?}\n{log}");
        assert!(log.contains(line), "{flags:?}: {log}");
    }
    Ok(())
}
