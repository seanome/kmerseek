"""Collect completed searches and the exact index diagnostics from a Sherlock results directory."""

import csv, re, sys
from pathlib import Path

root = Path(sys.argv[1])
day = sys.argv[2]
base = "84cda781b2d3db4ad26f0b317b39bc07ed7b461f"


def rows(file):
    return list(csv.DictReader(open("tables/" + file + ".csv")))


def write(file, fields, data):
    with open("tables/" + file + ".csv", "w") as out:
        w = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def value(pattern, line):
    m = re.search(pattern, line)
    return m[1] if m else ""


alph = rows("alphabets")
fail = []
metrics = []
fits = []
status = []
auto_choices = []
flags = dict(zip(["auto", "area", "filter"], rows("new_calibrations")))
for mode in ["check", *flags, "default"]:
    for record in alph:
        a = record["alphabet"]
        k = record["k"]
        if mode == "check" and a != "hp_lehninger2":
            continue
        if (mode == "default") == (a in ["hp_lehninger2", "gbmr4", "protein20"]):
            continue
        commit = flags[mode]["commit"] if mode in flags else base
        title = {
            "auto": "automatic closed form",
            "area": "search area by score length",
            "filter": "fit with the search's k-mer filter",
        }.get(mode, "default fit")
        desc = []
        for run in ["base", "known"]:
            stem = f"{mode}.{a}.{run}"
            log = root / (stem + ".index.log")
            counts = root / (stem + ".counts")
            text = log.read_text() if log.exists() else ""
            line = next(
                (l.strip() for l in text.splitlines() if "fitted now:" in l), ""
            )
            computed = mode == "auto" and "computed now: closed form" in text
            if computed:
                assert not line, stem
                line = next(
                    l for l in text.splitlines() if "computed now: closed form" in l
                )
                choice = re.search(
                    r"K and r_database: closed form .*: K ([0-9.]+), r_database (\S+)",
                    text,
                )
                assert choice and float(choice[2]) == 1, stem
            db = "E. coli" if run == "base" else "random, E. coli composition"
            if line:
                fit = dict(
                    alphabet=a,
                    k=k,
                    database=db,
                    index_name=mode,
                    rule="region-length-scaled",
                    seed=1,
                    log_file=log.name,
                )
                fit["null"] = "database"
                fit["closed_form_K_computed"] = value(
                    r"own match probability [0-9.]+: K (\S+)", text
                )
                for name, pattern in {
                    "K": r", K ([^,]+)",
                    "r_database": r"r_database (\S+) per",
                    "regions_in_fit": r"(\d+) regions",
                    "calibration_proteins": r"(\d+) database queries",
                    "fit_x_low_nats": r"fit on x ([\d.]+)\.\.",
                    "fit_x_high_nats": r"fit on x [\d.]+\.\.([\d.]+)",
                    "relatives_from_x_nats": r"relatives from x ([\d.]+)",
                    "rms_of_fit": r"rms ([\d.]+)",
                    "database_chance_match_rate": r"match probability ([\d.]+)",
                    "closed_form_lambda_nats_per_score_point_computed": r"closed form ([\d.]+) at",
                }.items():
                    fit[name] = value(pattern, line)
                if computed:
                    fit["K"], fit["r_database"] = choice.groups()
                    assert fit["K"] == fit["closed_form_K_computed"], stem
                else:
                    assert fit["fit_x_low_nats"] and fit["fit_x_high_nats"], line
                for col in ["K", "r_database"]:
                    assert fit[col], line
                fits.append(fit)
                if mode == "auto":
                    method = "closed form" if computed else "fitted"
                    auto_choices.append(
                        f"| {a} | {db} | {method} | {fit['K']} | {fit['r_database']} |"
                    )
            if not counts.exists():
                reason = "not measured (not started)"
                if text:
                    reason = (
                        "not measured (no fit)"
                        if not line
                        else "not measured (search incomplete)"
                    )
                elif desc:
                    reason = "not measured (stopped after first index)"
                detail = next(
                    (
                        l.strip()
                        for l in text.splitlines()
                        if any(
                            p in l
                            for p in (
                                "no fit",
                                "computed now:",
                                "Error:",
                                "nothing stored",
                                "too few to fit",
                                "could not fit",
                                "no positive",
                                "cannot fit",
                            )
                        )
                    ),
                    "",
                )
                if text and not detail:
                    detail = " ".join(text.splitlines()[-6:-2])
                fail.append(
                    dict(
                        alphabet=a,
                        k=k,
                        mode=mode,
                        run=run,
                        reason=reason,
                        diagnostic=detail,
                    )
                )
                desc.append(reason)
                continue
            assert line
            if computed:
                search = (root / f"{stem}.search.log").read_text()
                assert "stored in the index: closed form" in search, stem
                assert choice[0] in search, stem
            tab = list(csv.reader(counts.open()))
            assert len(tab) == 20 and len({(r[0], r[1]) for r in tab}) == 20
            for cutoff, g, n, f, e, v in tab:
                assert (
                    abs(float(e) - float(cutoff) * int(n)) < 1e-6
                    and abs(float(v) - int(f) / float(e)) < 1e-9
                )
                if g == "all":
                    assert int(n) == (759 if run == "base" else 551)
                    if float(cutoff) == 10:
                        desc.append(f"{float(v):.2f} ({f}/{float(e):g})")
                metrics.append(
                    dict(
                        run=(
                            mode
                            if mode in flags and run == "base"
                            else "check" if mode == "check" else run
                        ),
                        stem=stem,
                        alphabet=a,
                        k=k,
                        query_kind="shuffled" if run == "base" else "random",
                        query_species="yeast" if run == "base" else "ecoli",
                        query_subset="every 8th protein",
                        database=db,
                        rule="region-length-scaled",
                        fit=title,
                        min_shared_kmers=2,
                        max_evalue_kept=100,
                        cutoff=cutoff,
                        query_length_group=g,
                        n_queries=n,
                        pairs_found=f,
                        pairs_expected=e,
                        found_over_expected=v,
                        measured_on=day,
                        kmerseek_commit=commit,
                    )
                )
            if mode == "default":
                record["measured_on"] = day
        status.append(f"| {a} | {k} | {mode} | {desc[0]} | {desc[1]} |")
write(
    "part_b_found_over_expected",
    list(rows("found_over_expected_all_runs")[0]) + ["measured_on", "kmerseek_commit"],
    metrics,
)
write("part_b_fitted_constants", list(rows("fitted_constants_per_index")[0]), fits)
write("part_b_not_run", ["alphabet", "k", "mode", "run", "reason", "diagnostic"], fail)
write("alphabets", alph[0].keys(), alph)
with open("tables/part_b_status.md", "w") as out:
    print(
        f"""On {day} we used `{base[:8]}` for the HP check and default searches.
The automatic closed form used `{flags['auto']['commit'][:8]}` with `--ka-constants auto`.
The check repeats HP separately. It never replaces the December 25 series.
A dagger identifies later measurements.
The baseline used every eighth yeast protein (759 queries) shuffled with `shuffle_fasta_2mer.py`, seed 1, preserving adjacent residue counts.
The control used every eighth E. coli length (551 queries) with independently drawn residues, seed 1 for queries and seed 2 for the database.
The two columns give found over expected at E ≤ 10 with counts in parentheses.
All cutoffs and lengths are in `part_b_found_over_expected.csv` with the same count columns as the December 25 table.
The constants used for each search come from `part_b_fitted_constants.csv`, columns `K` and `r_database`.
The diagnostic column of `part_b_not_run.csv` records index messages.
Both fitted and computed constants support a search. A missing calibration stops that setting.

The search area by score length used `{flags['area']['commit'][:8]}` with `--ka-area score-length`.
It counts starting positions where the expected length of a chance match fits.
The fit with the search's k-mer filter used `{flags['filter']['commit'][:8]}` with `--ka-min-shared-kmers 2`.
It requires two shared k-mers during calibration as well as during the search.
For computed constants the fit range and residual columns are empty. The pair counts are measured.

| Alphabet | k | Search | Shuffled yeast | Random E. coli |
|---|---:|---|---|---|""",
        file=out,
    )
    print(*status, sep="\n", file=out)
    print("\n### Constants chosen by the automatic method\n", file=out)
    print("| Alphabet | Database | Method | K | r |\n|---|---|---|---:|---:|", file=out)
    print(*auto_choices, sep="\n", file=out)
with open("tables/part_b_status.md", "a") as out:
    print(
        """
### Random controls at all four cutoffs

The first four columns of numbers pool all 551 queries. The maximum covers four cutoffs and four length groups, using the unrounded ratios.
The limit is strict. A ratio above 1.25 excludes a setting under this check. A ratio below that limit can still be far below 1.
The same protein length groups can have few expected pairs at E ≤ 0.1, so the table includes the counts.
The reference is 1 for these pair counts. For protein20, see S6 and S7 for the separate whole-score comparison.

| Alphabet | Calibration | 100 | 10 | 1 | 0.1 | Maximum | Length | Cutoff | Found | Expected | Above 1.25 |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
""".rstrip(),
        file=out,
    )
    for stem in dict.fromkeys(
        r["stem"] for r in metrics if r["query_kind"] == "random"
    ):
        data = [r for r in metrics if r["stem"] == stem]
        high = max(
            (r for r in data if r["query_length_group"] != "all"),
            key=lambda r: float(r["found_over_expected"]),
        )
        pooled = {
            float(r["cutoff"]): float(r["found_over_expected"])
            for r in data
            if r["query_length_group"] == "all"
        }
        vals = " | ".join(f"{pooled[c]:.2f}" for c in [100, 10, 1, 0.1])
        maximum = float(high["found_over_expected"])
        print(
            f"| {high['alphabet']} | {stem.split('.')[0]} | {vals} | {maximum:.2f} | {high['query_length_group']} | {high['cutoff']} | {high['pairs_found']} | {float(high['pairs_expected']):g} | {'yes' if maximum>1.25 else 'no'} |",
            file=out,
        )
