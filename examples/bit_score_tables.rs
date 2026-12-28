//! Writes the two calculated tables of `docs/bit_scores/`: `bit_scores.tsv`, what a match and
//! a mismatch are worth in bits in every alphabet, and `scope40_near_calculated.tsv`, how
//! searches at the nearest tested penalties scored against searches at a penalty of 2.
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
use kmerseek::bit_scores::{match_rate_suited_by, BitScores};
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

/// Mismatches in a row that an extension at its best score still gets through. It stops when
/// the drop is more than the give-up margin.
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
        .collect::<Result<_>>()?;
        let rates = rows(
            &docs.join("bit_scores/copy_rates.tsv"),
            "identity alphabet copy_rate standard_error pairs families",
        )?;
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
         bits_per_position\tbits_per_position_now\tmatch_rate_suited_now\tmismatches_survived\n",
    );
    for range in tables.ranges() {
        for (name, u) in &tables.chances {
            let scores = tables.scores(range, name, *u)?;
            writeln!(
                table,
                "{range}\t{name}\t{u:.6}\t{:.4}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}",
                tables.copy_rate(range, name)?,
                scores.match_rate(),
                scores.match_bits(),
                scores.mismatch_bits(),
                scores.penalty(),
                scores.bits_per_position(),
                or_empty(scores.bits_per_position_at(DEFAULT_MISMATCH_PENALTY)),
                or_empty(match_rate_suited_by(*u, DEFAULT_MISMATCH_PENALTY)),
                mismatches_survived(scores.penalty()),
            )?;
        }
    }
    Ok(table)
}

/// One search of `scope40_scores.tsv`.
struct Search {
    ksize: u32,
    penalty: f64,
    score: f64,
}

/// The searches of each alphabet at the k where a penalty of 2 scores best: the one at 2, and
/// the tested penalties closest to the calculated one from below and from above. Choosing k
/// for the penalty of 2 can only favour 2. "Above" is left empty when it is 2 or more.
fn near_calculated(tables: &Tables, docs: &Path) -> Result<String> {
    let all =
        rows(&docs.join("bit_scores/scope40_scores.tsv"), "alphabet ksize penalty score kmerseek")?;
    let mut table = String::from(
        "alphabet\tksize\tcalculated_penalty\tscore_at_2\t\
         penalty_below\tscore_below\tpenalty_above\tscore_above\n",
    );
    for (name, u) in &tables.chances {
        let calculated = tables.scores(MAIN_RANGE, name, *u)?.penalty();
        let searches = all
            .iter()
            .filter(|row| row[0] == *name)
            .map(|row| {
                Ok(Search {
                    ksize: row[1].parse()?,
                    penalty: row[2].parse()?,
                    score: row[3].parse()?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let at_two = searches.iter().filter(|s| s.penalty == DEFAULT_MISMATCH_PENALTY);
        let Some(at_two) = at_two.max_by(|a, b| a.score.total_cmp(&b.score)) else {
            // cys2 was not searched.
            writeln!(table, "{name}\t\t{calculated:.3}\t\t\t\t\t")?;
            continue;
        };
        let same_k = || searches.iter().filter(|s| s.ksize == at_two.ksize);
        let below = same_k()
            .filter(|s| s.penalty <= calculated)
            .max_by(|a, b| a.penalty.total_cmp(&b.penalty));
        let above = same_k()
            .filter(|s| s.penalty > calculated && s.penalty < DEFAULT_MISMATCH_PENALTY)
            .min_by(|a, b| a.penalty.total_cmp(&b.penalty));
        let cells = |search: Option<&Search>| {
            search.map_or("\t".into(), |s| format!("{}\t{:.4}", s.penalty, s.score))
        };
        writeln!(
            table,
            "{name}\t{}\t{calculated:.3}\t{:.4}\t{}\t{}",
            at_two.ksize,
            at_two.score,
            cells(below),
            cells(above)
        )?;
    }
    Ok(table)
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [docs] = args.as_slice() else { bail!("usage: bit_score_tables DOCS_FOLDER") };
    let docs = Path::new(docs);
    let tables = Tables::read(docs)?;
    // Both are worked out before either is written, so that an error cannot leave tables
    // from different inputs side by side.
    let made = [
        ("bit_scores.tsv", bit_scores(&tables)?),
        ("scope40_near_calculated.tsv", near_calculated(&tables, docs)?),
    ];
    for (name, table) in made {
        fs::write(docs.join("bit_scores").join(name), table).with_context(|| name.to_string())?;
    }
    Ok(())
}
