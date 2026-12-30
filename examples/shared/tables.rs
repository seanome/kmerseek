//! Reads the tables of `docs/`, for the examples `bit_score_tables` and `pfam_pair_checks`.

use std::fs;
use std::path::Path;

use anyhow::{ensure, Context, Result};

/// The rows of a tab-separated table, after checking that its columns are the ones expected.
pub fn rows(path: &Path, columns: &str) -> Result<Vec<Vec<String>>> {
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
