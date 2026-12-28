//! Writes the two calculated tables of `docs/bit_scores/`: `bit_scores.tsv`, what a match and
//! a mismatch are worth in bits in every alphabet, and `scope40_near_calculated.tsv`, how
//! searches at the nearest tested penalties scored against searches at the default one.
//!
//! cargo run --no-default-features --example bit_score_tables -- docs
//!
//! It reads `chance_regions/alphabets.tsv` (u, the chance that two unrelated residues fall in
//! the same class), `bit_scores/copy_rates.tsv` (written by the example `copy_rates`) and
//! `bit_scores/scope40_scores.tsv` (written by `scripts/scope40_scores_by_penalty.py`).

use std::fmt::Write;
use std::fs;
use std::path::Path;

use anyhow::{bail, ensure, Context, Result};
use kmerseek::alphabets::Alphabet;
use kmerseek::bit_scores::{
    match_bits_at, match_rate_suited_by, nearest_tested, BitScores, IDENTITY_RANGES,
};
use kmerseek::search::{DEFAULT_MISMATCH_PENALTY, DEFAULT_XDROP};

/// The rows of a tab-separated table, after checking that its columns are the ones expected.
fn rows(path: &Path, columns: &str) -> Result<Vec<Vec<String>>> {
    let text = fs::read_to_string(path).with_context(|| path.display().to_string())?;
    let mut lines = text.lines();
    let header = lines.next().unwrap_or_default().replace('\t', " ");
    ensure!(header == columns, "{}: columns are {header}", path.display());
    let width = columns.split(' ').count();
    lines
        .map(|line| {
            let row: Vec<String> = line.split('\t').map(String::from).collect();
            ensure!(row.len() == width, "{}: not {width} columns: {row:?}", path.display());
            Ok(row)
        })
        .collect()
}

/// Six decimals, or nothing where there is no value.
fn or_empty(value: Option<f64>) -> String {
    value.map_or(String::new(), |x| format!("{x:.6}"))
}

/// Mismatches in a row that an extension at its best score still gets through at the default
/// give-up margin. It stops when the drop is more than the margin.
fn mismatches_survived(penalty: f64) -> f64 {
    (DEFAULT_XDROP / penalty).floor()
}

/// The identity range whose copy rates the page recommends.
const MAIN_RANGE: &str = "20-30%";

struct Tables {
    /// Alphabet and u, in the order of the project's other tables.
    chances: Vec<(String, f64)>,
    /// The rows of `copy_rates.tsv`.
    rates: Vec<Vec<String>>,
}

impl Tables {
    fn read(docs: &Path) -> Result<Self> {
        let chances = rows(
            &docs.join("chance_regions/alphabets.tsv"),
            "alphabet u lambda k_unseeded status",
        )?
        .into_iter()
        .map(|row| Ok((row[0].clone(), row[1].parse()?)))
        .collect::<Result<Vec<_>>>()?;
        let (found, expected) = (chances.len(), Alphabet::all().len());
        ensure!(found == expected, "alphabets.tsv: {found} alphabets, not {expected}");
        let rates = rows(
            &docs.join("bit_scores/copy_rates.tsv"),
            "identity alphabet copy_rate standard_error pairs families",
        )?;
        let (found, expected) = (rates.len(), IDENTITY_RANGES.len() * chances.len());
        ensure!(found == expected, "copy_rates.tsv: {found} rows, not {expected}");
        Ok(Self { chances, rates })
    }

    /// The identity ranges, in the order they were measured.
    fn ranges(&self) -> Vec<&str> {
        let mut ranges: Vec<&str> = self.rates.iter().map(|row| row[0].as_str()).collect();
        ranges.dedup();
        ranges
    }

    fn copy_rate(&self, range: &str, name: &str) -> Result<f64> {
        let row = self
            .rates
            .iter()
            .find(|row| row[0] == range && row[1] == name)
            .with_context(|| format!("no copy rate for {name} at {range}"))?;
        Ok(row[2].parse()?)
    }

    fn scores(&self, range: &str, name: &str, u: f64) -> Result<BitScores> {
        let copy_rate = self.copy_rate(range, name)?;
        BitScores::new(u, copy_rate)
            .with_context(|| format!("{name}: no scores for u {u}, copy rate {copy_rate}"))
    }
}

fn bit_scores(tables: &Tables) -> Result<String> {
    let mut table = String::from(
        "identity\talphabet\tu\tcopy_rate\tmatch_rate\tmatch_bits\tmismatch_bits\tpenalty\t\
         average_bits\tmatch_bits_at_default\taverage_bits_at_default\t\
         match_rate_suited_by_default\tmismatches_survived\n",
    );
    for range in tables.ranges() {
        for (name, u) in &tables.chances {
            let scores = tables.scores(range, name, *u)?;
            writeln!(
                table,
                "{range}\t{name}\t{u:.6}\t{:.4}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}",
                tables.copy_rate(range, name)?,
                scores.match_rate(),
                scores.match_bits(),
                scores.mismatch_bits(),
                scores.penalty(),
                scores.average_bits(),
                or_empty(match_bits_at(*u, DEFAULT_MISMATCH_PENALTY)),
                or_empty(scores.average_bits_at(DEFAULT_MISMATCH_PENALTY)),
                or_empty(match_rate_suited_by(*u, DEFAULT_MISMATCH_PENALTY)),
                mismatches_survived(scores.penalty()),
            )?;
        }
    }
    Ok(table)
}

/// The scores of one alphabet's searches, by k and penalty.
struct Searches(Vec<(u32, f64, String)>);

impl Searches {
    fn of(name: &str, all: &[Vec<String>]) -> Result<Self> {
        let rows = all.iter().filter(|row| row[0] == name);
        let parse = |row: &Vec<String>| Ok((row[1].parse()?, row[2].parse()?, row[3].clone()));
        let searches = rows.map(parse).collect::<Result<Vec<_>>>()?;
        // Only cys2 was not searched. Any other alphabet without rows means a broken table.
        ensure!(searches.is_empty() == (name == "cys2"), "{name}: {} searches", searches.len());
        Ok(Self(searches))
    }

    /// The score as it is in the table, or nothing when that search is not in it.
    fn score(&self, ksize: u32, penalty: Option<f64>) -> &str {
        let search = self.0.iter().find(|s| s.0 == ksize && Some(s.1) == penalty);
        search.map_or("", |s| &s.2)
    }
}

/// Every search at the default penalty beside those of the same alphabet and k at the two
/// tested penalties closest to the calculated one. A score is left empty when that search had
/// no fit, and "above" when no tested penalty lies between the calculated one and the default.
fn near_calculated(tables: &Tables, docs: &Path) -> Result<String> {
    let all =
        rows(&docs.join("bit_scores/scope40_scores.tsv"), "alphabet ksize penalty score kmerseek")?;
    let mut table = String::from(
        "alphabet\tcalculated_penalty\tksize\tscore_at_default\t\
         penalty_below\tscore_below\tpenalty_above\tscore_above\n",
    );
    for (name, u) in &tables.chances {
        let calculated = tables.scores(MAIN_RANGE, name, *u)?.penalty();
        let searches = Searches::of(name, &all)?;
        let at_default = || searches.0.iter().filter(|s| s.1 == DEFAULT_MISMATCH_PENALTY);
        ensure!(
            name == "cys2" || at_default().next().is_some(),
            "{name}: no search at the default"
        );
        let penalties: Vec<f64> = searches.0.iter().map(|s| s.1).collect();
        let (below, above) = nearest_tested(&penalties, calculated, DEFAULT_MISMATCH_PENALTY);
        let cells = |ksize: u32, penalty: Option<f64>| {
            let name = penalty.map_or(String::new(), |c| c.to_string());
            format!("{name}\t{}", searches.score(ksize, penalty))
        };
        for (ksize, _, score) in at_default() {
            let (below, above) = (cells(*ksize, below), cells(*ksize, above));
            writeln!(table, "{name}\t{calculated:.3}\t{ksize}\t{score}\t{below}\t{above}")?;
        }
    }
    Ok(table)
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [docs] = args.as_slice() else { bail!("usage: bit_score_tables DOCS_FOLDER") };
    let docs = Path::new(docs);
    let tables = Tables::read(docs)?;
    // Both are worked out before either is written, so that a wrong input changes neither.
    let made = [
        ("bit_scores.tsv", bit_scores(&tables)?),
        ("scope40_near_calculated.tsv", near_calculated(&tables, docs)?),
    ];
    for (name, table) in made {
        fs::write(docs.join("bit_scores").join(name), table).with_context(|| name.to_string())?;
    }
    Ok(())
}
