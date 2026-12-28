use approx::assert_relative_eq;

use crate::bit_scores::{aligned_counts, copy_rate, match_rate_suited_by, BitScores, AMINO_ACIDS};
use crate::hash_functions::residue_encoder;
use crate::search::karlin_altschul_lambda;

/// Worked by hand. Unrelated residues match 1 time in 4 and related ones 1 in 2:
///
/// ```text
///             related   unrelated   how much more often   bits
/// match         1/2        1/4             2               +1
/// mismatch      1/2        3/4            2/3              log2(2/3) = -0.585
/// ```
///
/// The copy rate c solves 1/2 = 1/4 + c 3/4, so c = 1/3.
#[test]
fn scores_worked_by_hand() {
    let scores = BitScores::new(0.25, 1.0 / 3.0).unwrap();
    assert_relative_eq!(scores.match_rate(), 0.5, max_relative = 1e-12);
    assert_relative_eq!(scores.match_bits(), 1.0, max_relative = 1e-12);
    assert_relative_eq!(scores.mismatch_bits(), -0.5849625007211563, max_relative = 1e-12);
    assert_relative_eq!(scores.penalty(), 0.5849625007211563, max_relative = 1e-12);
    assert_relative_eq!(scores.bits_per_position(), 0.20751874963942185, max_relative = 1e-12);
}

/// The mismatch score is log2(1 - c), so it must not move with the database's `u`.
#[test]
fn mismatch_bits_do_not_depend_on_u() {
    for u in [0.06, 0.3, 0.5, 0.7, 0.977] {
        let scores = BitScores::new(u, 0.4626).unwrap();
        assert_relative_eq!(scores.mismatch_bits(), -0.8959317735362834, max_relative = 1e-12);
    }
}

/// Scores in bits have lambda = ln 2 by definition. The search's own solver, given the
/// penalty for a +1 match, must find the match score times ln 2, at any `u` including
/// cys2's, where a penalty of 2 has no positive lambda.
#[test]
fn search_lambda_agrees_with_the_bits() {
    // protein20, gbmr7, hp_thomas_dill2 and cys2, from docs/bit_scores/bit_scores.tsv.
    let measured = [(0.061201, 0.1988), (0.439031, 0.2574), (0.504008, 0.4626), (0.977010, 0.2080)];
    for (u, c) in measured {
        let scores = BitScores::new(u, c).unwrap();
        let lambda = karlin_altschul_lambda(u, scores.penalty());
        let expected = scores.match_bits() * std::f64::consts::LN_2;
        assert_relative_eq!(lambda, expected, max_relative = 1e-9);
        let same = scores.bits_per_position_at(scores.penalty()).unwrap();
        assert_relative_eq!(same, scores.bits_per_position(), max_relative = 1e-9);
        let suited = match_rate_suited_by(u, scores.penalty()).unwrap();
        assert_relative_eq!(suited, scores.match_rate(), max_relative = 1e-9);
    }
}

/// At u = 1/2 and penalty 2, e^lambda is the golden ratio 1.618, so the scoring suits
/// related proteins that match at 0.809 of their positions.
#[test]
fn penalty_two_suits_a_match_rate_of_081_at_one_half() {
    let suited = match_rate_suited_by(0.5, 2.0).unwrap();
    assert_relative_eq!(suited, (1.0 + 5f64.sqrt()) / 4.0, max_relative = 1e-9);
}

/// Every other penalty must give fewer bits per position than the best one.
#[test]
fn no_other_penalty_gives_more_bits() {
    let scores = BitScores::new(0.4390, 0.2574).unwrap();
    for step in 1..=60 {
        let penalty = 0.8 + 0.05 * f64::from(step);
        let bits = scores.bits_per_position_at(penalty).unwrap();
        assert!(bits <= scores.bits_per_position() + 1e-12, "penalty {penalty}: {bits}");
    }
}

#[test]
fn chances_outside_zero_to_one_are_refused() {
    for (u, c) in [(0.0, 0.5), (1.0, 0.5), (0.5, 0.0), (0.5, 1.0), (0.5, -0.1), (f64::NAN, 0.5)] {
        assert_eq!(BitScores::new(u, c), None, "u {u}, copy rate {c}");
    }
    assert_eq!(BitScores::new(0.977, 0.5).unwrap().bits_per_position_at(2.0), None);
    assert_eq!(match_rate_suited_by(0.977, 2.0), None);
    assert_eq!(match_rate_suited_by(0.5, f64::NAN), None);
    assert_eq!(BitScores::new(0.5, 0.5).unwrap().bits_per_position_at(f64::NAN), None);
    assert_eq!(BitScores::new(0.0612, 1e-7), None);
}

/// Part of the BH3 motif of human BCL2 and BCL-xL, the last column a gap in BCL2:
///
/// ```text
/// BCL2     LRQAGDDFSR-     L1 R2 Q1 A1 G1 D2 F1 S1
///          || ||| |        6 of 10 aligned positions agree
/// BCL-xL   LREAGDEFELR     L2 R1 E3 A1 G1 D1 F1, without the R next to the gap
/// ```
///
/// By chance: L 1x2 + R 2x1 + A 1 + G 1 + D 2x1 + F 1 = 9 of 100. So the copy rate is
/// (0.60 - 0.09) / (1 - 0.09) = 51/91. Neither has a cysteine, so in cys2 every residue is
/// in the same class and there is no copy rate.
#[test]
fn copy_rate_of_a_bh3_motif_worked_by_hand() {
    let counts = aligned_counts("LRQAGDDFSR-", "lreagdefelr");
    let classes = |alphabet: &str| AMINO_ACIDS.map(residue_encoder(alphabet));
    let rate = copy_rate(&counts, &classes("protein20")).unwrap();
    assert_relative_eq!(rate, 51.0 / 91.0, max_relative = 1e-12);
    assert_eq!(copy_rate(&counts, &classes("cys2")), None);
    assert_eq!(copy_rate(&aligned_counts("--", "LR"), &classes("protein20")), None);
}
