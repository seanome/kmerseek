//! Measures the copy rate of every alphabet on aligned pairs of related proteins: how far
//! above chance two aligned residues fall in the same class (Cohen's kappa).
//!
//! cargo run --release --no-default-features --example copy_rates -- PAIRS.tsv docs/bit_scores/copy_rates.tsv
//!
//! `docs/bit_scores/README.md` says how PAIRS.tsv was made.

use std::collections::BTreeMap;
use std::fmt::Write;
use std::fs;

use anyhow::{bail, Context, Result};
use kmerseek::bit_scores::{copy_rate, IDENTITY_RANGES};

#[path = "shared/pfam_pairs.rs"]
mod pfam_pairs;
use pfam_pairs::{alphabets, for_each_pair};

/// The copy rates of the pairs in one identity range, for one alphabet.
#[derive(Default)]
struct Rates {
    /// The sum of the copy rates and the number of pairs, by protein family.
    by_family: BTreeMap<String, (f64, u32)>,
}

impl Rates {
    fn pairs(&self) -> u32 {
        self.by_family.values().map(|family| family.1).sum()
    }

    fn mean(&self) -> f64 {
        self.by_family.values().map(|family| family.0).sum::<f64>() / f64::from(self.pairs())
    }

    /// Standard error of the mean, with pairs of one family counted as dependent.
    fn standard_error(&self) -> f64 {
        let mean = self.mean();
        let squares: f64 =
            self.by_family.values().map(|&(sum, n)| (sum - mean * f64::from(n)).powi(2)).sum();
        squares.sqrt() / f64::from(self.pairs())
    }
}

/// The rates by identity range and alphabet, each as its place in its list.
type Table = BTreeMap<(usize, usize), Rates>;

fn measure(path: &str, alphabets: &[(&str, [u8; 20])]) -> Result<Table> {
    let mut table = Table::new();
    for_each_pair(path, |pair| {
        for (i, (_, classes)) in alphabets.iter().enumerate() {
            if let Some(rate) = copy_rate(&pair.counts, classes) {
                let rates = table.entry((pair.range, i)).or_default();
                let sum = rates.by_family.entry(pair.fields[0].to_string()).or_default();
                sum.0 += rate;
                sum.1 += 1;
            }
        }
    })?;
    Ok(table)
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [path, output] = args.as_slice() else { bail!("usage: copy_rates PAIRS.tsv OUTPUT.tsv") };
    let alphabets = alphabets();
    let mut text = String::from("identity\talphabet\tcopy_rate\tstandard_error\tpairs\tfamilies\n");
    for ((range, i), rates) in &measure(path, &alphabets)? {
        let (low, high) = IDENTITY_RANGES[*range];
        writeln!(
            text,
            "{low}-{high}%\t{}\t{:.4}\t{:.4}\t{}\t{}",
            alphabets[*i].0,
            rates.mean(),
            rates.standard_error(),
            rates.pairs(),
            rates.by_family.len()
        )?;
    }
    // Written last, so that a wrong input leaves the old table as it was.
    fs::write(output, text).with_context(|| output.to_string())
}
