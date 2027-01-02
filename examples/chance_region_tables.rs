//! Writes the tables of formula values in `docs/chance_regions/`. `chance_region_simulation`
//! writes the two `simulated_*` ones.
//!
//! ```text
//! cargo run --no-default-features --example chance_region_tables -- docs/chance_regions
//! ```
//!
//! It reads `amino_acid_counts.tsv` in that folder: how often each amino acid occurs in a set
//! of proteins. That gives the chance `u` that two unrelated residues fall in the same class
//! of each alphabet, and the number of residues that a search goes through.

use std::collections::BTreeMap;
use std::fmt::Write;
use std::fs;
use std::path::Path;

use anyhow::{bail, ensure, Context, Result};
use kmerseek::alphabets::Alphabet;
use kmerseek::chance_regions::{mismatches_allowed, stopping_drop, ChanceError, ChanceWalk};
use kmerseek::hash_functions::residue_encoder;
use kmerseek::search::DEFAULT_XDROP;

const AMINO_ACIDS: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

/// The bar in `mismatches_allowed.tsv`: about what an exact run of 18 matches is worth in a
/// two-letter alphabet with evenly used letters, where each match is worth 1 bit.
const REGION_BITS: f64 = 18.0;

/// Alphabets from most to fewest letters, cys2 last, as in the project's other figures.
const ALPHABETS: [&str; 24] = [
    "protein20",
    "massspec18",
    "uniprot18",
    "hsdm17",
    "wass14",
    "mmseqs12",
    "sdm12",
    "funcgroups8",
    "gbmr7",
    "dayhoff6",
    "aro_hyd_arg_chg_pol5",
    "wwmj5",
    "aro_hyd_chg_pol4",
    "gbmr4",
    "polarity4",
    "hp_lehninger_hpc3",
    "hp_pbotc_1st_ed_hpc3",
    "hp_kyte_doolittle2",
    "hp_lehninger2",
    "hp_lehninger_c_nonpolar2",
    "hp_pbotc_1st_ed2",
    "hp_thomas_dill2",
    "hp_thomas_dill_no_c2",
    "cys2",
];

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [folder] = args.as_slice() else {
        bail!("usage: chance_region_tables FOLDER, which holds amino_acid_counts.tsv");
    };
    let folder = Path::new(folder);
    let listed = ALPHABETS.len();
    ensure!(listed == Alphabet::all().len(), "{listed} alphabets listed, not all of kmerseek's");
    let counts = read_counts(&folder.join("amino_acid_counts.tsv"))?;
    // Every table is worked out before the first is written, so that an error cannot leave
    // tables from two protein sets side by side.
    let tables = [
        ("lambda_and_k.tsv", lambda_and_k()?),
        ("seed_probability.tsv", seed_probabilities()?),
        ("lambda_with_drop.tsv", drops()?),
        ("give_up_margin.tsv", give_up_margin()?),
        ("alphabets.tsv", alphabets(&counts)?),
        ("score_for_bits.tsv", scores_for_bits(&counts)?),
        ("mismatches_allowed.tsv", mismatches(&counts)?),
        ("search_size.tsv", search_sizes(&counts)?),
    ];
    for (name, table) in tables {
        fs::write(folder.join(name), table).with_context(|| name.to_string())?;
    }
    Ok(())
}

/// The count of each of the 20 amino acids, from a table with the columns amino_acid, count.
fn read_counts(path: &Path) -> Result<BTreeMap<u8, u64>> {
    let text = fs::read_to_string(path).with_context(|| path.display().to_string())?;
    let mut counts = BTreeMap::new();
    for line in text.lines().skip(1) {
        let (residue, count) = line.split_once('\t').with_context(|| format!("no tab: {line}"))?;
        counts.insert(*residue.as_bytes().first().context("no amino acid")?, count.parse()?);
    }
    ensure!(counts.keys().eq(AMINO_ACIDS), "{} needs one row per amino acid", path.display());
    ensure!(counts.values().any(|&count| count > 0), "{} counts nothing", path.display());
    Ok(counts)
}

fn lambda_and_k() -> Result<String> {
    let mut table = String::from("u\tlambda\tk_unseeded\n");
    for step in 1..=133 {
        let u = step as f64 / 200.0;
        let walk = ChanceWalk::new(u)?;
        writeln!(table, "{u}\t{:.12}\t{:.12}", walk.lambda(), walk.k_unseeded())?;
    }
    Ok(table)
}

fn seed_probabilities() -> Result<String> {
    let mut table = String::from("u\tscore\tk\tlow\thigh\thighest_score\tresidual\n");
    for (u, score) in [(0.50, 30), (0.55, 42), (0.60, 72)] {
        for k in 18..=23 {
            let p = ChanceWalk::new(u)?.seed_probability(k, score)?;
            writeln!(
                table,
                "{u}\t{score}\t{k}\t{:.12}\t{:.12}\t{}\t{:.1e}",
                p.low, p.high, p.highest_score, p.residual
            )?;
        }
    }
    Ok(table)
}

fn drops() -> Result<String> {
    let mut table = String::from("u\tdrop\tlambda\tlambda_with_drop\n");
    for u in [0.50, 0.55, 0.60] {
        let walk = ChanceWalk::new(u)?;
        for drop in 1..=30 {
            let stopped = walk.lambda_with_drop(drop)?;
            writeln!(table, "{u}\t{drop}\t{:.12}\t{stopped:.12}", walk.lambda())?;
        }
    }
    Ok(table)
}

/// The search's default give-up margin and the drop at which an extension then stops.
fn give_up_margin() -> Result<String> {
    Ok(format!("give_up_margin\tdrop\n{DEFAULT_XDROP}\t{}\n", stopping_drop(DEFAULT_XDROP)?))
}

/// The chance that two residues drawn from `counts` fall in the same class.
fn match_probability(counts: &BTreeMap<u8, u64>, alphabet: &str) -> f64 {
    let encode = residue_encoder(alphabet);
    let total: u64 = counts.values().sum();
    let mut classes: BTreeMap<u8, u64> = BTreeMap::new();
    for (&residue, count) in counts {
        *classes.entry(encode(residue)).or_default() += count;
    }
    classes.values().map(|&n| (n as f64 / total as f64).powi(2)).sum()
}

/// The score needed for 10 to 40 bits, which is also the shortest region that can get there.
/// Left empty where the formula for bits does not hold.
fn scores_for_bits(counts: &BTreeMap<u8, u64>) -> Result<String> {
    let mut table = String::from("alphabet\tu\tbits\tscore\n");
    for name in ALPHABETS {
        let u = match_probability(counts, name);
        // An alphabet without a positive lambda has no score for any bits.
        let Ok(walk) = ChanceWalk::new(u) else { continue };
        for bits in 10..=40 {
            let score = match walk.score_for_bits(bits.into()) {
                Ok(score) => score.to_string(),
                Err(ChanceError::ScoreTooLow(_) | ChanceError::BitsTooHigh(_)) => String::new(),
                Err(error) => return Err(error).with_context(|| name.to_string()),
            };
            writeln!(table, "{name}\t{u:.6}\t{bits}\t{score}")?;
        }
    }
    Ok(table)
}

/// Mismatches that still leave `REGION_BITS`, for regions of 1 to 60 positions.
fn mismatches(counts: &BTreeMap<u8, u64>) -> Result<String> {
    let mut table = String::from("alphabet\tbits\tscore\tlength\tmismatches_allowed\n");
    for name in ["protein20", "dayhoff6", "gbmr4", "hp_lehninger2"] {
        let score = ChanceWalk::new(match_probability(counts, name))
            .and_then(|walk| walk.score_for_bits(REGION_BITS))
            .with_context(|| format!("{name} at {REGION_BITS} bits"))?;
        for length in 1..=60 {
            let allowed =
                mismatches_allowed(length, score).map_or(String::new(), |x| x.to_string());
            writeln!(table, "{name}\t{REGION_BITS}\t{score}\t{length}\t{allowed}")?;
        }
    }
    Ok(table)
}

/// The bits at which a query of 250 residues expects one chance region: log2(m n).
fn search_sizes(counts: &BTreeMap<u8, u64>) -> Result<String> {
    let mut table =
        String::from("target\tquery_residues\ttarget_residues\tbits_for_one_chance_region\n");
    for (name, residues) in [("one_protein", 250), ("protein_file", counts.values().sum())] {
        let bits = (250.0 * residues as f64).log2();
        writeln!(table, "{name}\t250\t{residues}\t{bits:.2}")?;
    }
    Ok(table)
}

fn alphabets(counts: &BTreeMap<u8, u64>) -> Result<String> {
    let mut table = String::from("alphabet\tu\tlambda\tk_unseeded\tstatus\n");
    for name in ALPHABETS {
        Alphabet::from_moltype(name).with_context(|| format!("no alphabet {name}"))?;
        let u = match_probability(counts, name);
        match ChanceWalk::new(u) {
            Ok(walk) => {
                let (lambda, k) = (walk.lambda(), walk.k_unseeded());
                writeln!(table, "{name}\t{u:.6}\t{lambda:.6}\t{k:.6}\tsupported")?
            }
            Err(_) => writeln!(table, "{name}\t{u:.6}\t\t\tunsupported: u is 2/3 or more")?,
        }
    }
    Ok(table)
}
