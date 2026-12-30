//! The aligned pairs of related proteins that the examples `copy_rates` and
//! `pfam_pair_checks` read. `docs/bit_scores/README.md` says how the file was made.

use std::fs::File;
use std::io::{BufRead, BufReader};

use anyhow::{bail, ensure, Context, Result};
use kmerseek::alphabets::{Alphabet, CANONICAL_AA};
use kmerseek::bit_scores::{aligned_counts, identity_range, AlignedCounts};
use kmerseek::hash_functions::residue_encoder;

/// Pairs with fewer aligned positions are left out, as in analysis notebook 230.
const MIN_POSITIONS: u32 = 50;

/// One aligned pair of related proteins.
pub struct Pair<'a> {
    /// Its place in `IDENTITY_RANGES`.
    pub range: usize,
    /// How often each amino acid is aligned with each other one.
    pub counts: AlignedCounts,
    /// The four columns of the file: Pfam family, share of identical residues, and the two
    /// sequences with gaps.
    pub fields: [&'a str; 4],
}

/// The pair on one line of the file, or `None` when it is outside every identity range or
/// too short.
fn parse(line: &str) -> Result<Option<Pair<'_>>> {
    let columns: Vec<&str> = line.split('\t').collect();
    let Ok(fields) = <[&str; 4]>::try_from(columns) else { bail!("not 4 fields: {line}") };
    let [_, identity, query, target] = fields;
    let counts = aligned_counts(query, target)
        .with_context(|| format!("sequences of unequal length: {line}"))?;
    let identity: f64 = identity.parse().with_context(|| line.to_string())?;
    ensure!((0.0..=1.0).contains(&identity), "identity is not a share from 0 to 1: {line}");
    let Some(range) = identity_range(identity) else { return Ok(None) };
    let long_enough = counts.iter().flatten().sum::<u32>() >= MIN_POSITIONS;
    Ok(long_enough.then_some(Pair { range, counts, fields }))
}

/// Calls `visit` on every pair of the file that is long enough and in an identity range.
/// The file has the columns family, seqid_ali (share of identical residues, 0 to 1), qaln and
/// taln (the two gapped sequences).
pub fn for_each_pair(path: &str, mut visit: impl FnMut(&Pair)) -> Result<()> {
    let mut lines = BufReader::new(File::open(path).with_context(|| path.to_string())?).lines();
    let header = lines.next().context("no header")??;
    ensure!(header == "family\tseqid_ali\tqaln\ttaln", "unexpected header: {header}");
    let mut visited = 0;
    for line in lines {
        let line = line?;
        if let Some(pair) = parse(&line)? {
            visit(&pair);
            visited += 1;
        }
    }
    ensure!(visited > 0, "{path}: no pair in any identity range");
    Ok(())
}

/// The name of every alphabet and the class of each amino acid in it.
pub fn alphabets() -> Vec<(&'static str, [u8; 20])> {
    let names = Alphabet::all().iter().map(|alphabet| alphabet.to_moltype());
    names.map(|name| (name, CANONICAL_AA.map(residue_encoder(name)))).collect()
}
