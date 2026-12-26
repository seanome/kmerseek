#!/usr/bin/env python3
"""Gather the result folders of run_alphabet.sbatch into the Part B tables.

    python collect.py --results FOLDER --tables ../../tables

FOLDER holds one folder per calibration (out_base, out_auto, out_area, out_filter), and in
each one folder per alphabet. Writes part_b_found_over_expected.csv, part_b_not_run.csv,
part_b_fitted_constants.csv, the fit's own lines of every index log (part_b_logs/), and the
column measured_on of alphabets.csv. A search with no fit gives no rows, only its reason.
"""

import argparse
import csv
import re
from pathlib import Path

from found_over_expected import COLUMNS

FITS = {
    "out_base": ("default", "default fit"),
    "out_auto": ("auto", "automatic closed form"),
    "out_area": ("area", "search area by score length"),
    "out_filter": ("filter", "fit with the search's k-mer filter"),
}
DATABASES = {"base": "E. coli", "known": "random, E. coli composition"}
CONSTANTS = (
    "alphabet,k,database,index_name,rule,null,seed,calibration_proteins,regions_in_fit,K,"
    "r_database,fit_x_low_nats,fit_x_high_nats,relatives_from_x_nats,rms_of_fit,"
    "database_chance_match_rate,closed_form_K_computed,"
    "closed_form_lambda_nats_per_score_point_computed,log_file"
).split(",")
NOT_RUN = ("alphabet", "k", "run", "fit", "written_in_figure", "short_reason", "log_words")
NUMBER = r"(-?[\d.]+(?:e-?\d+)?)"


def first(pattern, words):
    match = re.search(pattern, words)
    return match[1].rstrip(".") if match else ""


def fit_lines(log):
    """The part of an index log that is about the fit."""
    lines = log.replace("\r", "\n").splitlines()
    start = next((i for i, w in enumerate(lines) if w.startswith("Fitting r_database")), None)
    if start is None:
        return ""
    keep = [w for w in lines[start:] if w.strip() and not w.startswith("Database saved")]
    return "\n".join(keep) + "\n"


def constants(words):
    """Fitted or computed constants of one log as {column: text}; None when it has neither."""
    line = first(r"((?:fitted|computed) now: .*)", words)
    if not line:
        return None
    fitted = line.startswith("fitted")
    source = line if fitted else first(r"(K and r_database: closed form.*)", words)
    ends = re.search(rf"fit on x {NUMBER}\.\.{NUMBER}", line)
    return {
        "calibration_proteins": first(r"(\d+) database queries", line),
        "regions_in_fit": first(r"(\d+) regions", line),
        "K": first(rf"\bK {NUMBER}", source),
        "r_database": first(rf"r_database {NUMBER}", source),
        "fit_x_low_nats": ends[1] if ends else "",
        "fit_x_high_nats": ends[2] if ends else "",
        "relatives_from_x_nats": first(rf"relatives from x {NUMBER}", line),
        "rms_of_fit": first(rf"rms {NUMBER}", line),
        "database_chance_match_rate": first(rf"own match probability {NUMBER}", words),
        "closed_form_K_computed": first(rf"own match probability [\d.]+: K {NUMBER}", words),
        "closed_form_lambda_nats_per_score_point_computed":
            first(rf"closed form {NUMBER} at the database", line),
    }


def reason(folder, run, words):
    """(words in the figure, short reason, log words) when a run gave no numbers, else None."""
    steps = folder / "status.tsv"
    status = {}
    if steps.exists():
        for line in steps.read_text().splitlines():
            step, code, _ = line.split("\t")
            status[step] = int(code)
    for step in ("index", "search", "count"):
        code = status.get(f"{run}.{step}")
        if code == 124:
            return "not measured (over 60 minutes)", "over 60 minutes", ""
        if step == "index" and code == 0 and constants(words) is None:
            return "not measured (no fit)", "no fit", (
                first(r"(\d+ queries gave .*)", words) or " ".join(words.split()))
        if code is None and run != "base" and constants(fit_lines(
                (folder / "base.index.log").read_text())) is None:
            return "not measured (not run)", "not run", (
                "not started, because the first index gave no fit")
        if code is None:
            return "not measured (out of time)", "out of time", f"{step} did not end"
        if code:
            log = (folder / f"{run}.{step}.log").read_text().splitlines()
            return f"not measured ({step} failed)", f"{step} failed", " ".join(log[-3:])
    return None


def write(path, columns, rows):
    with open(path, "w", newline="") as f:
        out = csv.DictWriter(f, columns, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--tables", type=Path, required=True)
    args = parser.parse_args()
    with open(args.tables / "alphabets.csv", newline="") as f:
        alphabets = list(csv.DictReader(f))
    (args.tables / "part_b_logs").mkdir(exist_ok=True)
    values, missing, fits = [], [], []
    for folder_name, (index_name, fit) in FITS.items():
        for a in alphabets:
            name, folder = a["alphabet"], args.results / folder_name / a["alphabet"]
            expected = (index_name != "default" and name in ("hp_lehninger2", "gbmr4", "protein20")
                        or index_name == "default" and a["measured_on"] != "2026-12-25")
            if not folder.exists():
                if expected:
                    missing += [dict(zip(NOT_RUN, (name, a["k"], run, fit,
                                                   "not measured (out of time)", "out of time",
                                                   "never started"))) for run in DATABASES]
                continue
            for run, database in DATABASES.items():
                log = folder / f"{run}.index.log"
                words = fit_lines(log.read_text()) if log.exists() else ""
                why = reason(folder, run, words)
                found = constants(words)
                if words:
                    log_name = f"part_b_logs/index.{name}.{run}.{index_name}.log"
                    (args.tables / log_name).write_text(words)
                if found:
                    fits.append(found | dict(
                        alphabet=name, k=a["k"], database=database, index_name=index_name,
                        rule="region-length-scaled", null="database", seed=1,
                        log_file=log_name))
                if why:
                    missing.append(dict(zip(NOT_RUN, (name, a["k"], run, fit, *why))))
                    continue
                with open(folder / f"{run}.rows.csv", newline="") as f:
                    rows = list(csv.DictReader(f))
                if not rows:
                    raise ValueError(f"{folder}/{run}.rows.csv is empty")
                values += rows
                if index_name == "default" and a["measured_on"] == "":
                    a["measured_on"] = rows[0]["measured_on"]
    write(args.tables / "part_b_found_over_expected.csv", COLUMNS, values)
    write(args.tables / "part_b_not_run.csv", NOT_RUN, missing)
    write(args.tables / "part_b_fitted_constants.csv", CONSTANTS, fits)
    write(args.tables / "alphabets.csv", list(alphabets[0]), alphabets)
    print(f"{len(values)} rows, {len(fits)} fits, {len(missing)} searches not measured")


if __name__ == "__main__":
    main()
