//! Measures the copy rate of every alphabet on aligned pairs of related proteins: how far
//! above chance two aligned residues fall in the same class (Cohen's kappa).
//!
//! cargo run --release --no-default-features --example copy_rates -- PAIRS.tsv > docs/bit_scores/copy_rates.tsv
//!
//! PAIRS.tsv has the columns family, seqid_ali (share of identical residues, 0 to 1), qaln
//! and taln (the two gapped sequences). `docs/bit_scores/README.md` says how it was made.

use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader};

use anyhow::{bail, ensure, Context, Result};
use kmerseek::alphabets::Alphabet;
use kmerseek::hash_functions::residue_encoder;

const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// Pairs with fewer aligned positions are left out, as in analysis notebook 230.
const MIN_POSITIONS: u32 = 50;

/// Identity ranges in percent. The lower end is left out of a range, the upper end is in it.
const RANGES: [(u32, u32); 4] = [(10, 20), (20, 30), (30, 40), (40, 50)];

/// How often each amino acid of one protein is aligned with each of the other.
type Aligned = [[u32; 20]; 20];

/// The copy rates of the pairs in one identity range, for one alphabet.
#[derive(Default)]
struct Rates {
    /// The sum of the copy rates and the number of pairs, by protein family.
    by_family: HashMap<String, (f64, u32)>,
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

/// The index of an amino acid, or `None` for a gap or an ambiguous residue.
fn amino_acid(residue: u8) -> Option<usize> {
    AMINO_ACIDS.iter().position(|&aa| aa == residue.to_ascii_uppercase())
}

fn aligned(query: &str, target: &str) -> Aligned {
    let mut counts = [[0; 20]; 20];
    for (q, t) in query.bytes().zip(target.bytes()) {
        if let (Some(q), Some(t)) = (amino_acid(q), amino_acid(t)) {
            counts[q][t] += 1;
        }
    }
    counts
}

/// (agreement - chance) / (1 - chance), with chance from the two sequences' own class
/// counts. `None` when both sequences hold a single class, the same one: they then agree
/// everywhere whether related or not.
fn copy_rate(counts: &Aligned, classes: &[u8; 20]) -> Option<f64> {
    let (mut same, mut total) = (0, 0);
    let mut shares: BTreeMap<u8, (u32, u32)> = BTreeMap::new();
    for (q, row) in counts.iter().enumerate() {
        for (t, &n) in row.iter().enumerate() {
            total += n;
            same += if classes[q] == classes[t] { n } else { 0 };
            shares.entry(classes[q]).or_default().0 += n;
            shares.entry(classes[t]).or_default().1 += n;
        }
    }
    let by_chance: u64 = shares.values().map(|&(q, t)| u64::from(q) * u64::from(t)).sum();
    let all = u64::from(total) * u64::from(total);
    let agreement = u64::from(same) * u64::from(total);
    (by_chance < all)
        .then(|| (agreement as f64 - by_chance as f64) / (all as f64 - by_chance as f64))
}

fn identity_range(identity: f64) -> Option<usize> {
    RANGES.iter().position(|&(low, high)| {
        identity > f64::from(low) / 100.0 && identity <= f64::from(high) / 100.0
    })
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [path] = args.as_slice() else { bail!("usage: copy_rates PAIRS.tsv") };
    let alphabets: Vec<(&str, [u8; 20])> = Alphabet::all()
        .iter()
        .map(|alphabet| {
            (alphabet.to_moltype(), AMINO_ACIDS.map(residue_encoder(alphabet.to_moltype())))
        })
        .collect();
    let mut rates: BTreeMap<(usize, usize), Rates> = BTreeMap::new();
    let mut lines = BufReader::new(File::open(path).with_context(|| path.clone())?).lines();
    let header = lines.next().context("no header")??;
    ensure!(header == "family\tseqid_ali\tqaln\ttaln", "unexpected header: {header}");
    for line in lines {
        let line = line?;
        let fields: Vec<&str> = line.split('\t').collect();
        let [family, identity, query, target] = fields[..] else { bail!("not 4 fields: {line}") };
        ensure!(query.len() == target.len(), "sequences of unequal length: {line}");
        let Some(range) = identity_range(identity.parse()?) else { continue };
        let counts = aligned(query, target);
        if counts.iter().flatten().sum::<u32>() < MIN_POSITIONS {
            continue;
        }
        for (i, (_, classes)) in alphabets.iter().enumerate() {
            if let Some(rate) = copy_rate(&counts, classes) {
                let rates = rates.entry((range, i)).or_default();
                let sum = rates.by_family.entry(family.to_string()).or_default();
                sum.0 += rate;
                sum.1 += 1;
            }
        }
    }
    println!("identity\talphabet\tcopy_rate\tstandard_error\tpairs\tfamilies");
    for ((range, i), rates) in &rates {
        let (low, high) = RANGES[*range];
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
