# Supplementary Figures S1 to S7: are kmerseek's E-values right?

This folder holds seven supplementary figures, their legends, the tables they are drawn from and the
scripts that draw them. The question is whether random proteins get as many hits as kmerseek's
E-values say they should. S1 and S7 take two pages each (a and b).

## Redraw everything

```bash
make PYTHON=python3
```

`make` needs Python 3.10 or newer with matplotlib, pandas and numpy, but no network and no kmerseek
binary. `make` writes `figures/` (PDF, SVG with editable text, 300-dpi PNG), `legends.md` and `tables/drawn_values/`, which
lists every drawn value with its counts and source row. `make test` checks the counting script of
Part B and also needs pytest.

## What is in `tables/`

- **Part A**: the tables of 25 December 2026 (kmerseek 0.6.1, commit `3eb942c`), unchanged. Their
  own `README.md` describes every column.
- **Part B**: measured for this folder on 26 December 2026. Marked † in every figure.
  - The 21 other alphabets, with the default calibration, at commit `3eb942c`. Two searches each:
    shuffled yeast proteins against E. coli, and random proteins against random proteins.
  - HP (`hp_lehninger2`, k = 15) again, as a check on the method.
  - HP, `gbmr4` and `protein20` with three new calibrations, each built from its own branch
    (`new_calibrations.csv`).
  - Results: `part_b_found_over_expected.csv`. Fitted constants: `part_b_fitted_constants.csv`. What
    was not measured and why: `part_b_not_run.csv`. Logs of the index builds: `part_b_logs/`.
  - Every calibration for the other alphabets: `part_b_by_calibration.csv` (figure S1c), and
    `part_b_by_calibration_not_run.csv`.
- `alphabets.csv`: the 24 alphabets of `kmerseek index --help`, with the k used and the date measured.

## Measuring Part B again

The scripts are in `scripts/part_b/`. They ran as Slurm jobs on a cluster, with 60 minutes allowed
for each index and each search. In order: `build.sbatch` (one kmerseek commit), `make_queries.py`
(shuffled and random proteins), `run_alphabet.sbatch` (index, search and count for one alphabet),
`collect.py` (writes the Part B tables).

## Fonts

Arial for text and titles, Courier New for code names. On Linux the Liberation fonts, which have the
same letter widths, take their place. The scripts stop with an error when neither is installed.
