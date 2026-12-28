//! Measures the copy rate of every alphabet on aligned pairs of related proteins: how far
//! above chance two aligned residues fall in the same class (Cohen's kappa).
//!
//! cargo run --release --no-default-features --example copy_rates -- PAIRS.tsv > docs/bit_scores/copy_rates.tsv
//!
//! PAIRS.tsv has the columns family, seqid_ali (share of identical residues, 0 to 1), qaln
//! and taln (the two gapped sequences). `docs/bit_scores/README.md` says how it was made.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

use anyhow::{bail, ensure, Context, Result};
use kmerseek::alphabets::{Alphabet, CANONICAL_AA};
use kmerseek::bit_scores::{
    aligned_counts, copy_rate, identity_range, AlignedCounts, IDENTITY_RANGES,
};
use kmerseek::hash_functions::residue_encoder;

/// Pairs with fewer aligned positions are left out, as in analysis notebook 230.
const MIN_POSITIONS: u32 = 50;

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

/// One aligned pair of related proteins.
struct Pair<'a> {
    family: &'a str,
    /// Its place in `IDENTITY_RANGES`.
    range: usize,
    counts: AlignedCounts,
}

/// The pair on one line of the file, or `None` when it is outside every identity range or
/// too short.
fn parse(line: &str) -> Result<Option<Pair<'_>>> {
    let fields: Vec<&str> = line.split('\t').collect();
    let [family, identity, query, target] = fields[..] else { bail!("not 4 fields: {line}") };
    let counts = aligned_counts(query, target)
        .with_context(|| format!("sequences of unequal length: {line}"))?;
    let identity: f64 = identity.parse().with_context(|| line.to_string())?;
    ensure!((0.0..=1.0).contains(&identity), "identity is not a share from 0 to 1: {line}");
    let Some(range) = identity_range(identity) else { return Ok(None) };
    let long_enough = counts.iter().flatten().sum::<u32>() >= MIN_POSITIONS;
    Ok(long_enough.then_some(Pair { family, range, counts }))
}

/// The name of every alphabet and the class of each amino acid in it.
fn alphabets() -> Vec<(&'static str, [u8; 20])> {
    let names = Alphabet::all().iter().map(|alphabet| alphabet.to_moltype());
    names.map(|name| (name, CANONICAL_AA.map(residue_encoder(name)))).collect()
}

/// The rates by identity range and alphabet, each as its place in its list.
type Table = BTreeMap<(usize, usize), Rates>;

fn measure(path: &str, alphabets: &[(&str, [u8; 20])]) -> Result<Table> {
    let mut table = Table::new();
    let mut lines = BufReader::new(File::open(path).with_context(|| path.to_string())?).lines();
    let header = lines.next().context("no header")??;
    ensure!(header == "family\tseqid_ali\tqaln\ttaln", "unexpected header: {header}");
    for line in lines {
        let line = line?;
        let Some(pair) = parse(&line)? else { continue };
        for (i, (_, classes)) in alphabets.iter().enumerate() {
            if let Some(rate) = copy_rate(&pair.counts, classes) {
                let rates = table.entry((pair.range, i)).or_default();
                let sum = rates.by_family.entry(pair.family.to_string()).or_default();
                sum.0 += rate;
                sum.1 += 1;
            }
        }
    }
    ensure!(!table.is_empty(), "{path}: no pair in any identity range");
    Ok(table)
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [path] = args.as_slice() else { bail!("usage: copy_rates PAIRS.tsv") };
    let alphabets = alphabets();
    let table = measure(path, &alphabets)?;
    println!("identity\talphabet\tcopy_rate\tstandard_error\tpairs\tfamilies");
    for ((range, i), rates) in &table {
        let (low, high) = IDENTITY_RANGES[*range];
        println!(
            "{low}-{high}%\t{}\t{:.4}\t{:.4}\t{}\t{}",
            alphabets[*i].0,
            rates.mean(),
            rates.standard_error(),
            rates.pairs(),
            rates.by_family.len()
        );
    }
    Ok(())
}
