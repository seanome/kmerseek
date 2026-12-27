//! Writes the tables behind `docs/chance_regions/`.
//!
//! cargo run --no-default-features --example chance_region_tables -- PROTEINS.fasta OUT_DIR
//!
//! The proteins give one thing only: how often each amino acid occurs, and from that the
//! chance `u` that two unrelated residues fall in the same class of each alphabet.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};
use kmerseek::alphabets::Alphabet;
use kmerseek::chance_regions::{mismatches_allowed, ChanceWalk};
use kmerseek::hash_functions::residue_encoder;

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
    let [proteins, out] = args.as_slice() else {
        bail!("usage: chance_region_tables PROTEINS.fasta OUT_DIR");
    };
    // Counted first, so that unusable proteins leave the existing tables as they are.
    let counts = count_amino_acids(proteins)?;
    let out = Path::new(out);
    fs::create_dir_all(out)?;
    write_lambda_and_k(out)?;
    write_seed_probabilities(out)?;
    write_drops(out)?;
    write_alphabets(&counts, out)?;
    write_scores_for_bits(&counts, out)?;
    write_mismatches(&counts, out)?;
    write_search_sizes(&counts, out)
}

fn table(out: &Path, name: &str, header: &str) -> Result<BufWriter<File>> {
    let mut file = BufWriter::new(File::create(out.join(name))?);
    writeln!(file, "{header}")?;
    Ok(file)
}

fn write_lambda_and_k(out: &Path) -> Result<()> {
    let mut file = table(out, "lambda_and_k.tsv", "u\tlambda\tk_unseeded")?;
    for step in 1..=133 {
        let u = step as f64 / 200.0;
        let walk = ChanceWalk::new(u)?;
        writeln!(file, "{u}\t{:.12}\t{:.12}", walk.lambda(), walk.k_unseeded())?;
    }
    // A `BufWriter` that is dropped hides a failed write.
    file.flush()?;
    Ok(())
}

fn write_seed_probabilities(out: &Path) -> Result<()> {
    let header = "u\tscore\tk\tlow\thigh\thighest_score\tresidual";
    let mut file = table(out, "seed_probability.tsv", header)?;
    for (u, score) in [(0.50, 30), (0.55, 42), (0.60, 72)] {
        for k in 18..=23 {
            let p = ChanceWalk::new(u)?.seed_probability(k, score)?;
            writeln!(
                file,
                "{u}\t{score}\t{k}\t{:.12}\t{:.12}\t{}\t{:.1e}",
                p.low, p.high, p.highest_score, p.residual
            )?;
        }
    }
    file.flush()?;
    Ok(())
}

fn write_drops(out: &Path) -> Result<()> {
    let mut file = table(out, "lambda_with_drop.tsv", "u\tdrop\tlambda\tlambda_with_drop")?;
    for u in [0.50, 0.55, 0.60] {
        let walk = ChanceWalk::new(u)?;
        for drop in 1..=30 {
            let stopped = walk.lambda_with_drop(drop)?;
            writeln!(file, "{u}\t{drop}\t{:.12}\t{stopped:.12}", walk.lambda())?;
        }
    }
    file.flush()?;
    Ok(())
}

/// Counts of the 20 amino acids, in upper or lower case, which `kmerseek index` treats alike
/// too. Every other letter (X, U, B, ...) is left out.
fn count_amino_acids(path: &str) -> Result<BTreeMap<u8, u64>> {
    let mut counts: BTreeMap<u8, u64> = AMINO_ACIDS.iter().map(|&aa| (aa, 0)).collect();
    let mut reader = needletail::parse_fastx_file(path).with_context(|| path.to_string())?;
    while let Some(record) = reader.next() {
        for residue in record?.seq().iter() {
            if let Some(count) = counts.get_mut(&residue.to_ascii_uppercase()) {
                *count += 1;
            }
        }
    }
    if counts.values().all(|&count| count == 0) {
        bail!("{path} holds none of the 20 amino acids");
    }
    Ok(counts)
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
fn write_scores_for_bits(counts: &BTreeMap<u8, u64>, out: &Path) -> Result<()> {
    let mut file = table(out, "score_for_bits.tsv", "alphabet\tu\tbits\tscore")?;
    for name in ALPHABETS {
        let u = match_probability(counts, name);
        // An alphabet without a positive lambda has no score for any bits.
        let Ok(walk) = ChanceWalk::new(u) else { continue };
        for bits in 10..=40 {
            writeln!(file, "{name}\t{u:.6}\t{bits}\t{}", walk.score_for_bits(bits.into())?)?;
        }
    }
    file.flush()?;
    Ok(())
}

/// Mismatches that still leave `REGION_BITS`, for regions of 1 to 60 positions.
fn write_mismatches(counts: &BTreeMap<u8, u64>, out: &Path) -> Result<()> {
    let header = "alphabet\tbits\tscore\tlength\tmismatches_allowed";
    let mut file = table(out, "mismatches_allowed.tsv", header)?;
    for name in ["protein20", "dayhoff6", "gbmr4", "hp_lehninger2"] {
        let score =
            ChanceWalk::new(match_probability(counts, name))?.score_for_bits(REGION_BITS)?;
        for length in 1..=60 {
            let allowed =
                mismatches_allowed(length, score).map_or(String::new(), |x| x.to_string());
            writeln!(file, "{name}\t{REGION_BITS}\t{score}\t{length}\t{allowed}")?;
        }
    }
    file.flush()?;
    Ok(())
}

/// The bits at which a query of 250 residues expects one chance region: log2(m n).
fn write_search_sizes(counts: &BTreeMap<u8, u64>, out: &Path) -> Result<()> {
    let header = "target\tquery_residues\ttarget_residues\tbits_for_one_chance_region";
    let mut file = table(out, "search_size.tsv", header)?;
    for (name, residues) in [("one_protein", 250), ("ecoli_proteins", counts.values().sum())] {
        let bits = (250.0 * residues as f64).log2();
        writeln!(file, "{name}\t250\t{residues}\t{bits:.2}")?;
    }
    file.flush()?;
    Ok(())
}

fn write_alphabets(counts: &BTreeMap<u8, u64>, out: &Path) -> Result<()> {
    if ALPHABETS.len() != Alphabet::all().len() {
        bail!("{} alphabets listed, kmerseek has {}", ALPHABETS.len(), Alphabet::all().len());
    }
    let mut file = table(out, "alphabets.tsv", "alphabet\tu\tlambda\tk_unseeded\tstatus")?;
    for name in ALPHABETS {
        Alphabet::from_moltype(name).with_context(|| format!("no alphabet {name}"))?;
        let u = match_probability(counts, name);
        match ChanceWalk::new(u) {
            Ok(walk) => {
                let (lambda, k) = (walk.lambda(), walk.k_unseeded());
                writeln!(file, "{name}\t{u:.6}\t{lambda:.6}\t{k:.6}\tsupported")?
            }
            Err(_) => writeln!(file, "{name}\t{u:.6}\t\t\tunsupported: u is 2/3 or more")?,
        }
    }
    file.flush()?;
    Ok(())
}
