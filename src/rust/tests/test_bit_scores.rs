use approx::assert_relative_eq;

use crate::alphabets::{Alphabet, CANONICAL_AA};
use crate::bit_scores::{
    aligned_counts, copy_rate, identity_range, match_bits_at, match_rate_suited_by, nearest_tested,
    BitScores,
};
use crate::hash_functions::residue_encoder;
use crate::search::{karlin_altschul_lambda, DEFAULT_MISMATCH_PENALTY, DEFAULT_XDROP};

/// u of cys2 in the *E. coli* proteins, `docs/chance_regions/alphabets.tsv`. Nearly every
/// residue is in one class, and a penalty of 2 has no positive lambda.
const CYS2_U: f64 = 0.977010;

/// The rows of a table in `docs/`, without its header.
fn published(name: &str) -> Vec<Vec<String>> {
    let path = format!("{}/docs/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(path).unwrap();
    text.lines().skip(1).map(|line| line.split('\t').map(String::from).collect()).collect()
}

/// Worked by hand. Unrelated residues match 1 time in 4 and related ones 1 in 2:
///
/// ```text
///             related   unrelated   how much more often   bits
/// match         1/2        1/4             2               +1
/// mismatch      1/2        3/4            2/3              log2(2/3) = -0.585
/// ```
///
/// The copy rate solves 1/2 = 1/4 + copy_rate 3/4, so it is 1/3.
#[test]
fn scores_worked_by_hand() {
    let scores = BitScores::new(0.25, 1.0 / 3.0).unwrap();
    assert_relative_eq!(scores.match_rate(), 0.5, max_relative = 1e-12);
    assert_relative_eq!(scores.match_bits(), 1.0, max_relative = 1e-12);
    assert_relative_eq!(scores.mismatch_bits(), -0.5849625007211563, max_relative = 1e-12);
    assert_relative_eq!(scores.penalty(), 0.5849625007211563, max_relative = 1e-12);
    // (1 - 0.585) / 2
    assert_relative_eq!(scores.average_bits(), 0.20751874963942185, max_relative = 1e-12);
}

/// The mismatch score is log2(1 - copy_rate), so it must not move with the database's `u`. At
/// a copy rate of 3/4 it is log2(1/4) = -2.
#[test]
fn mismatch_bits_do_not_depend_on_u() {
    for u in [0.06, 0.3, 0.5, 0.7, CYS2_U] {
        let scores = BitScores::new(u, 0.75).unwrap();
        assert_relative_eq!(scores.mismatch_bits(), -2.0, max_relative = 1e-12);
    }
}

/// `bit_scores.tsv` holds, for every alphabet and identity range, what the module computes
/// from the u and the copy rates of the two tables it is made from.
///
/// Scores in bits have lambda = ln 2 by definition. The search's own solver, given the
/// penalty for a +1 match, must find the match score times ln 2, at any `u`.
#[test]
fn the_published_scores_match_the_module() {
    let chances = published("chance_regions/alphabets.tsv");
    let rates = published("bit_scores/copy_rates.tsv");
    let table = published("bit_scores/bit_scores.tsv");
    assert_eq!(chances.len(), Alphabet::all().len());
    assert_eq!((rates.len(), table.len()), (4 * chances.len(), 4 * chances.len()));
    let cell = |x: Option<f64>| x.map_or(String::new(), |x| format!("{x:.6}"));
    for row in table {
        let name = &row[1];
        let u: f64 = chances.iter().find(|chance| chance[0] == *name).unwrap()[1].parse().unwrap();
        let rate = &rates.iter().find(|rate| rate[..2] == row[..2]).unwrap()[2];
        assert_eq!(row[2..4], [format!("{u:.6}"), rate.clone()], "{name}");
        let scores = BitScores::new(u, rate.parse().unwrap()).unwrap();
        let penalty = scores.penalty();
        let expected = [
            Some(scores.match_rate()),
            Some(scores.match_bits()),
            Some(scores.mismatch_bits()),
            Some(penalty),
            Some(scores.average_bits()),
            match_bits_at(u, DEFAULT_MISMATCH_PENALTY),
            scores.average_bits_at(DEFAULT_MISMATCH_PENALTY),
            match_rate_suited_by(u, DEFAULT_MISMATCH_PENALTY),
        ];
        assert_eq!(row[4..12], expected.map(cell), "{name}");
        assert_eq!(row[12], (DEFAULT_XDROP / penalty).floor().to_string(), "{name}");

        let lambda = karlin_altschul_lambda(u, penalty);
        let bits = scores.match_bits();
        assert_relative_eq!(lambda, bits * std::f64::consts::LN_2, max_relative = 1e-9);
        let average = scores.average_bits_at(penalty).unwrap();
        assert_relative_eq!(average, scores.average_bits(), max_relative = 1e-9);
        let suited = match_rate_suited_by(u, penalty).unwrap();
        assert_relative_eq!(suited, scores.match_rate(), max_relative = 1e-9);
    }
}

/// `scope40_near_calculated.tsv` holds every search at the default penalty, beside the scores
/// that `scope40_scores.tsv` has at the two nearest tested penalties.
#[test]
fn the_published_comparison_matches_the_searches() {
    let scores = published("bit_scores/bit_scores.tsv");
    let searches = published("bit_scores/scope40_scores.tsv");
    let table = published("bit_scores/scope40_near_calculated.tsv");
    let number = |cell: &str| cell.parse::<f64>().unwrap();
    let at_default = searches.iter().filter(|s| number(&s[2]) == DEFAULT_MISMATCH_PENALTY);
    // 300 searches ran at a penalty of 2, and 93 of them had no fit.
    assert_eq!((table.len(), at_default.count()), (207, 207));
    let score = |name: &str, ksize: &str, penalty: f64| {
        let search =
            searches.iter().find(|s| s[0] == name && s[1] == ksize && number(&s[2]) == penalty);
        search.map_or(String::new(), |s| s[3].clone())
    };
    for row in table {
        let (name, ksize) = (&row[0], &row[2]);
        let main = scores.iter().find(|s| s[0] == "20-30%" && s[1] == *name).unwrap();
        assert_eq!(row[1], format!("{:.3}", number(&main[7])), "{name}");
        let tested: Vec<f64> =
            searches.iter().filter(|s| s[0] == *name).map(|s| number(&s[2])).collect();
        let (below, above) = nearest_tested(&tested, number(&main[7]), DEFAULT_MISMATCH_PENALTY);
        assert_eq!(row[3], score(name, ksize, DEFAULT_MISMATCH_PENALTY), "{name}");
        for (cells, penalty) in [(&row[4..6], below), (&row[6..8], above)] {
            let expected = penalty
                .map_or([String::new(), String::new()], |c| [c.to_string(), score(name, ksize, c)]);
            assert_eq!(cells, expected, "{name} k = {ksize}");
        }
    }
}

/// `pfam_pair_checks.tsv` was measured at the penalties that `bit_scores.tsv` has now, in the
/// same order. Its other columns need the pair file, which is not in the repository.
#[test]
fn the_pair_checks_used_the_published_penalties() {
    let scores = published("bit_scores/bit_scores.tsv");
    let main: Vec<_> = scores.iter().filter(|row| row[0] == "20-30%").collect();
    let checks = published("bit_scores/pfam_pair_checks.tsv");
    assert_eq!((checks.len(), main.len()), (24, 24));
    for (check, main) in checks.iter().zip(main) {
        let penalty: f64 = main[7].parse().unwrap();
        assert_eq!(check[..2], [main[1].clone(), format!("{penalty:.3}")]);
    }
}

/// A penalty equal to the calculated one counts as below it. The default and penalties past
/// it are never chosen.
#[test]
fn nearest_tested_penalties() {
    let tested = [2.0, 0.142, 0.064, 0.211, 0.07, 2.11];
    assert_eq!(nearest_tested(&tested, 0.158, 2.0), (Some(0.142), Some(0.211)));
    assert_eq!(nearest_tested(&tested, 0.142, 2.0), (Some(0.142), Some(0.211)));
    assert_eq!(nearest_tested(&tested, 0.05, 2.0), (None, Some(0.064)));
    assert_eq!(nearest_tested(&tested, 1.047, 2.0), (Some(0.211), None));
    assert_eq!(nearest_tested(&tested, 47.8, 2.0), (Some(0.211), None));
    assert_eq!(nearest_tested(&[], 0.158, 2.0), (None, None));
}

/// The lower end of a range is left out and the upper end is in it.
#[test]
fn identity_ranges() {
    let ranges = [0.1, 0.101, 0.2, 0.201, 0.3, 0.4, 0.5, 0.501, f64::NAN].map(identity_range);
    let expected = [None, Some(0), Some(0), Some(1), Some(1), Some(2), Some(3), None, None];
    assert_eq!(ranges, expected);
}

/// At u = 1/2 and penalty 2, e^lambda is the golden ratio 1.618, so the scoring suits
/// related proteins that match at 0.809 of their positions.
#[test]
fn penalty_two_suits_a_match_rate_of_081_at_one_half() {
    let suited = match_rate_suited_by(0.5, 2.0).unwrap();
    assert_relative_eq!(suited, (1.0 + 5f64.sqrt()) / 4.0, max_relative = 1e-9);
}

/// Penalties from 0.35 to 3.3 on both sides of the best one, which is 0.585 as in
/// `scores_worked_by_hand`, must give a lower average. At u = 1/4 a lambda needs a penalty
/// above 1/3.
#[test]
fn no_other_penalty_gives_a_higher_average() {
    let scores = BitScores::new(0.25, 1.0 / 3.0).unwrap();
    for step in 0..60 {
        let penalty = 0.35 + 0.05 * f64::from(step);
        let bits = scores.average_bits_at(penalty).unwrap();
        assert!(bits < scores.average_bits(), "penalty {penalty}: {bits}");
    }
}

#[test]
fn chances_outside_zero_to_one_are_refused() {
    for (u, rate) in [(0.0, 0.5), (1.0, 0.5), (0.5, 0.0), (0.5, 1.0), (0.5, -0.1), (f64::NAN, 0.5)]
    {
        assert_eq!(BitScores::new(u, rate), None, "u {u}, copy rate {rate}");
    }
    assert_eq!(BitScores::new(CYS2_U, 0.5).unwrap().average_bits_at(2.0), None);
    assert_eq!(match_rate_suited_by(CYS2_U, 2.0), None);
    assert_eq!(match_bits_at(CYS2_U, 2.0), None);
    assert_eq!(match_rate_suited_by(0.5, f64::NAN), None);
    assert_eq!(BitScores::new(0.5, 0.5).unwrap().average_bits_at(f64::NAN), None);
    assert_eq!(BitScores::new(0.0612, 1e-7), None);
    // The match rate rounds down to u, so a match would be worth 0 bits.
    assert_eq!(BitScores::new(1.0 - 1e-11, 1e-6), None);
}

/// Part of the BH1 motif of human BCL2 (P10415, residues 137-146) and BAX (Q07812, residues
/// 99-109), which has one residue more:
///
/// ```text
/// BCL2 137  LFRDG-VNWGR  146    L1 F1 R2 D1 G2 V1 N1 W1
///            | ||  ||||         7 of 10 aligned positions agree
/// BAX   99  MFSDGNFNWGR  109    M1 F2 S1 D1 G2 N1 W1 R1, without the N next to the gap
/// ```
///
/// By chance: F 1x2 + R 2x1 + D 1 + G 2x2 + N 1 + W 1 = 11 of 100. So the copy rate is
/// (0.70 - 0.11) / (1 - 0.11) = 59/89.
///
/// In dayhoff6 the classes are AGPST, C, DENQ, HKR, ILMV and FWY. L with M now agrees too,
/// so 8 of 10 do. By chance: AGPST 2x3 + DENQ 2x2 + HKR 2x1 + ILMV 2x1 + FWY 2x3 = 20 of 100
/// (BCL2 has G2, D N, R2, L V and F W; BAX has S G2, D N, R, M and F2 W). So the copy rate is
/// (0.80 - 0.20) / (1 - 0.20) = 0.75.
///
/// Neither has a cysteine, so in cys2 every residue is in
/// the same class and there is no copy rate. Drawn in
/// `docs/bit_scores/copy_rate_bcl2_bax_bh1.png`.
#[test]
fn copy_rate_of_a_bh1_motif_worked_by_hand() {
    let counts = aligned_counts("LFRDG-VNWGR", "mfsdgnfnwgr").unwrap();
    let classes = |alphabet: &str| CANONICAL_AA.map(residue_encoder(alphabet));
    let rate = copy_rate(&counts, &classes("protein20")).unwrap();
    assert_relative_eq!(rate, 59.0 / 89.0, max_relative = 1e-12);
    let rate = copy_rate(&counts, &classes("dayhoff6")).unwrap();
    assert_relative_eq!(rate, 0.75, max_relative = 1e-12);
    assert_eq!(copy_rate(&counts, &classes("cys2")), None);
    assert_eq!(copy_rate(&aligned_counts("--", "LR").unwrap(), &classes("protein20")), None);
}

/// Counts pooled over many pairs can pass 2^32 positions. Half of them A with A and half C
/// with D: agreement is 1/2 and chance 1/4, so the copy rate is 1/3.
#[test]
fn copy_rate_of_nine_billion_positions() {
    let mut counts = [[0; 20]; 20];
    (counts[0][0], counts[1][2]) = (u32::MAX, u32::MAX);
    assert_relative_eq!(copy_rate(&counts, CANONICAL_AA).unwrap(), 1.0 / 3.0, max_relative = 1e-12);
}

#[test]
fn sequences_of_unequal_length_are_refused() {
    assert_eq!(aligned_counts("LFRDG", "MFS"), None);
}
