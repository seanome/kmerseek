//! Checks the calculated penalties on aligned pairs of related proteins at 20-30% identity,
//! and writes `docs/bit_scores/pfam_pair_checks.tsv`:
//!
//! cargo run --release --no-default-features --example pfam_pair_checks -- PAIRS.tsv docs/bit_scores
//!
//! For every alphabet: the share of pairs whose own u leaves no lambda; the copy rate from
//! the counts of all pairs together; the penalty with u from these pairs; how far an
//! extension gets at several give-up margins; and how much a margin raises lambda.
//! The folder must hold `bit_scores.tsv` and `scope40_near_calculated.tsv`.

use std::collections::HashMap;
use std::fmt::Write;
use std::fs;
use std::path::Path;

use anyhow::{bail, ensure, Context, Result};
use kmerseek::alphabets::CANONICAL_AA;
use kmerseek::bit_scores::{copy_rate, AlignedCounts, BitScores, IDENTITY_RANGES};
use kmerseek::search::{karlin_altschul_lambda, DEFAULT_MISMATCH_PENALTY, DEFAULT_XDROP};

#[path = "shared/pfam_pairs.rs"]
mod pfam_pairs;
use pfam_pairs::{alphabets, for_each_pair};

#[path = "shared/tables.rs"]
mod tables;
use tables::rows;

/// Added to a margin, so that rounding does not decide whether a drop equal to it ends the
/// extension.
const ROUNDING: f64 = 1e-6;

/// The chance that a residue of one protein and one of the other fall in the same class.
fn chance_of_same(counts: &AlignedCounts, classes: &[u8; 20]) -> f64 {
    let (mut query, mut target, mut total) = ([0.0; 256], [0.0; 256], 0.0);
    for (row, &query_class) in counts.iter().zip(classes) {
        for (&n, &target_class) in row.iter().zip(classes) {
            query[usize::from(query_class)] += f64::from(n);
            target[usize::from(target_class)] += f64::from(n);
            total += f64::from(n);
        }
    }
    query.iter().zip(&target).map(|(a, b)| a * b).sum::<f64>() / (total * total)
}

/// For each stretch of a pair without a gap or an ambiguous residue, whether the two
/// residues of every position fall in the same class.
fn stretches(sequences: [&str; 2], class_of: &[Option<u8>; 256]) -> Vec<Vec<bool>> {
    let mut stretches = vec![Vec::new()];
    for (a, b) in sequences[0].bytes().zip(sequences[1].bytes()) {
        match (class_of[usize::from(a)], class_of[usize::from(b)]) {
            (Some(a), Some(b)) => stretches.last_mut().unwrap().push(a == b),
            _ => stretches.push(Vec::new()),
        }
    }
    stretches
}

/// The positions on either side of every run of `ksize` or more matches, read outwards.
fn sides(stretch: &[bool], ksize: usize) -> Vec<Vec<bool>> {
    let mut sides = Vec::new();
    let mut start = 0;
    for run in stretch.chunk_by(|a, b| a == b) {
        let end = start + run.len();
        if run[0] && run.len() >= ksize {
            sides.push(stretch[..start].iter().rev().copied().collect());
            sides.push(stretch[end..].to_vec());
        }
        start = end;
    }
    sides
}

/// How many positions an extension keeps: up to its last best score, before the score is more
/// than `margin` below the best. The rule of search.
fn kept(side: &[bool], penalty: f64, margin: f64) -> usize {
    let (mut score, mut best, mut kept) = (0.0, 0.0, 0);
    for (i, &same) in side.iter().enumerate() {
        score += if same { 1.0 } else { -penalty };
        if score > best {
            (best, kept) = (score, i + 1);
        } else if best - score > margin + ROUNDING {
            break;
        }
    }
    kept
}

/// Lambda on one side of a seed when an extension ends more than `margin` below its best.
///
/// From one best score to the next, the score either rises by some amount h or falls too far
/// and the extension ends. Lambda solves: sum over h of Pr(h) e^(lambda h) = 1. Without a
/// margin that is the usual lambda. `None` when the usual one does not exist.
fn lambda_with_margin(u: f64, penalty: f64, margin: f64) -> Option<f64> {
    let usual = karlin_altschul_lambda(u, penalty);
    if usual == 0.0 {
        return None;
    }
    // Pr(b mismatches so far) after n positions, for the walks that are still going.
    let mut walks = HashMap::from([(0u32, 1.0)]);
    let mut rises: Vec<(f64, f64)> = Vec::new();
    for n in 1u32.. {
        let mut next: HashMap<u32, f64> = HashMap::new();
        for (b, chance) in walks {
            for (b, chance) in [(b, chance * u), (b + 1, chance * (1.0 - u))] {
                let score = f64::from(n - b) - penalty * f64::from(b);
                if score > ROUNDING {
                    rises.push((score, chance));
                } else if -score <= margin + ROUNDING {
                    *next.entry(b).or_default() += chance;
                }
            }
        }
        walks = next;
        if walks.values().sum::<f64>() < 1e-12 {
            break;
        }
    }
    let total = |lambda: f64| rises.iter().map(|(h, p)| p * (lambda * h).exp()).sum::<f64>();
    let (mut low, mut high) = (usual / 2.0, usual);
    while total(high) < 1.0 {
        high *= 2.0;
    }
    for _ in 0..60 {
        let middle = (low + high) / 2.0;
        if total(middle) < 1.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    Some(low)
}

/// The penalty and margin pairs that `kept` is measured at: 4, 4.5 and 8 times the
/// calculated penalty, it with the default margin, and both defaults.
fn settings(penalty: f64) -> [(f64, f64); 5] {
    [
        (penalty, 4.0 * penalty),
        (penalty, 4.5 * penalty),
        (penalty, 8.0 * penalty),
        (penalty, DEFAULT_XDROP),
        (DEFAULT_MISMATCH_PENALTY, DEFAULT_XDROP),
    ]
}

/// What is counted for one alphabet.
struct Checks {
    name: &'static str,
    classes: [u8; 20],
    /// The class of each amino acid letter.
    class_of: [Option<u8>; 256],
    /// u in the *E. coli* proteins.
    u: f64,
    /// The calculated penalty at 20-30% identity.
    penalty: f64,
    /// The shortest k with a SCOPe40 search, or nothing for cys2.
    ksize: Option<usize>,
    /// Pairs without lambda at the calculated penalty and at the default.
    no_lambda: [u32; 2],
    /// Positions kept at each of `settings`, and all positions beside a run of matches.
    kept: [usize; 5],
    beside: usize,
}

impl Checks {
    fn add(&mut self, counts: &AlignedCounts, sequences: [&str; 2]) {
        let u = chance_of_same(counts, &self.classes);
        for (n, penalty) in self.no_lambda.iter_mut().zip([self.penalty, DEFAULT_MISMATCH_PENALTY])
        {
            *n += u32::from(karlin_altschul_lambda(u, penalty) == 0.0);
        }
        let Some(ksize) = self.ksize else { return };
        for stretch in stretches(sequences, &self.class_of) {
            for side in sides(&stretch, ksize) {
                self.beside += side.len();
                for (sum, (penalty, margin)) in self.kept.iter_mut().zip(settings(self.penalty)) {
                    *sum += kept(&side, penalty, margin);
                }
            }
        }
    }

    fn row(&self, pairs: u32, all: &AlignedCounts, rate: f64) -> Result<String> {
        let share = |n: u32| format!("{:.4}", f64::from(n) / f64::from(pairs));
        let pooled = copy_rate(all, &self.classes).context("no pooled copy rate")?;
        let with_pfam_u =
            BitScores::new(chance_of_same(all, &self.classes), rate).context("no scores")?;
        let mut cells = vec![
            self.name.to_string(),
            format!("{:.3}", self.penalty),
            self.ksize.map_or(String::new(), |k| k.to_string()),
            share(self.no_lambda[0]),
            share(self.no_lambda[1]),
            format!("{pooled:.4}"),
            format!("{:.3}", with_pfam_u.penalty()),
        ];
        cells.extend(self.kept.map(|n| match self.beside {
            0 => String::new(),
            beside => format!("{:.4}", n as f64 / beside as f64),
        }));
        cells.extend(settings(self.penalty).map(|(penalty, margin)| {
            let rise = lambda_with_margin(self.u, penalty, margin)
                .map(|lambda| lambda / karlin_altschul_lambda(self.u, penalty) - 1.0);
            rise.map_or(String::new(), |rise| format!("{rise:.4}"))
        }));
        Ok(cells.join("\t"))
    }
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [path, folder] = args.as_slice() else {
        bail!("usage: pfam_pair_checks PAIRS.tsv BIT_SCORES_FOLDER")
    };
    let folder = Path::new(folder);
    let scores = rows(
        &folder.join("bit_scores.tsv"),
        "identity alphabet u copy_rate match_rate match_bits mismatch_bits penalty average_bits \
         match_bits_at_default average_bits_at_default match_rate_suited_by_default \
         mismatches_survived",
    )?;
    let near = rows(
        &folder.join("scope40_near_calculated.tsv"),
        "alphabet calculated_penalty ksize score_at_default penalty_below score_below \
         penalty_above score_above",
    )?;
    let mut checks = Vec::new();
    let mut rates = Vec::new();
    let alphabets = alphabets();
    for row in scores.iter().filter(|row| row[0] == "20-30%") {
        let alphabet = alphabets.iter().find(|(name, _)| row[1] == *name);
        let &(name, classes) = alphabet.with_context(|| format!("no alphabet {}", row[1]))?;
        let ksizes = near.iter().filter(|row| row[0] == name).map(|row| row[2].parse());
        let ksizes = ksizes.collect::<Result<Vec<usize>, _>>()?;
        // Only cys2 was not searched. Any other alphabet without a k means a broken table.
        ensure!(ksizes.is_empty() == (name == "cys2"), "{name}: {} k-mer sizes", ksizes.len());
        let mut class_of = [None; 256];
        for (aa, class) in CANONICAL_AA.iter().zip(classes) {
            class_of[usize::from(*aa)] = Some(class);
        }
        rates.push(row[3].parse::<f64>()?);
        checks.push(Checks {
            name,
            classes,
            class_of,
            u: row[2].parse()?,
            penalty: row[7].parse()?,
            ksize: ksizes.into_iter().min(),
            no_lambda: [0; 2],
            kept: [0; 5],
            beside: 0,
        });
    }
    let (found, expected) = (checks.len(), alphabets.len());
    ensure!(found == expected, "bit_scores.tsv: {found} alphabets at 20-30%, not {expected}");
    let (mut pairs, mut all) = (0, [[0u32; 20]; 20]);
    for_each_pair(path, |pair| {
        if IDENTITY_RANGES[pair.range] != (20, 30) {
            return;
        }
        pairs += 1;
        for (sum, n) in all.iter_mut().flatten().zip(pair.counts.iter().flatten()) {
            *sum += n;
        }
        for check in &mut checks {
            check.add(&pair.counts, [pair.fields[2], pair.fields[3]]);
        }
    })?;
    let mut table = String::from(
        "alphabet\tpenalty\tksize\tno_lambda\tno_lambda_at_default\tcopy_rate_pooled\t\
         penalty_with_pfam_u\tkept_margin_4x\tkept_margin_4.5x\tkept_margin_8x\tkept_margin_8\t\
         kept_at_default\tlambda_rise_4x\tlambda_rise_4.5x\tlambda_rise_8x\tlambda_rise_margin_8\t\
         lambda_rise_at_default\n",
    );
    for (check, rate) in checks.iter().zip(rates) {
        writeln!(table, "{}", check.row(pairs, &all, rate)?)?;
    }
    let output = folder.join("pfam_pair_checks.tsv");
    fs::write(&output, table).with_context(|| output.display().to_string())
}
