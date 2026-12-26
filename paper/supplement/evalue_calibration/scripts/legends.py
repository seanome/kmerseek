"""Write the legends and the denominator tables from the same selections as the figures."""

from pathlib import Path
from data import (
    auto_control,
    A,
    B,
    cuts,
    draws,
    fmt,
    known,
    names,
    new,
    read,
    runs,
    series,
)
from S4_controls import fetch, rows, rules
from style import key

print("# Supplementary figures on E-value calibration")
print("""
At cutoff c, each query and target count once if their lowest region E-value is at most c.
The expected count is c times all queries searched, including queries with no hits.
A ratio of 1 means the two counts agree. Above 1, more pairs pass than expected.
For comparisons restricted to an annotation group, the tables give the expected count for that group.
An annotation can be missing even when two proteins are related.

HP groups amino acids into two classes and uses 15 residues per k-mer, a consecutive stretch of residues.
gbmr4 uses four classes and 10 residues. protein20 keeps all 20 amino acids and uses five residues.
The default fit estimates two constants from matches between 200 calibration proteins and the database.
The scale K multiplies the expected count. The slope r determines how fast the count falls as the score increases.
The closed form calculates the constants from a formula.
""")
common = "The grey band covers 0.80 to 1.25. The grey line marks 1.00. A red dashed line marks 1.25. Red rings flag larger values."
range_text = "Thin lines show a computed approximate 95% range from counting noise, (found ± 1.96 √found) / expected."
symbols = "Measured black circles show the default rule, squares the rule `pair`, and triangles the rule `region-scaled`. The rules estimate the chance of a residue match from the length-adjusted region, the whole pair or the region with the full overlap factor, respectively."
variants = (
    symbols
    + " Black plus signs allow one shared k-mer. Teal circles use a fit on shuffled sequences. Grey filled marks use the closed form with K = 0.93 and r = 1."
)
draw = "Upright ticks show computed ratios after scoring the same search with different calibration proteins. Open grey circles show the computed ratio expected from whole score steps."
source = "The 25 December 2026 searches used kmerseek 0.6.1 at `3eb942c`. "
counts = "In `found_over_expected_all_runs.csv`, each `stem` identifies one search. The tables below give `n_queries`, `pairs_found`, `pairs_expected` and `found_over_expected`. "
again = "In `experiment-critic/found_over_expected_under_other_draws.csv`, `search` and `refit` identify each draw. The columns are `queries`, `found_pairs`, `expected_pairs` and `found_over_expected`. For the automatic choice, the fit spans at least four whole scores or the program uses the closed form when available. The computed reference uses `model_step_factor` in `comparisons/overview_by_setting_query_kind_rule_fit.csv`."
missing = "Values smaller than 0.005 round to 0.00. Parentheses show the counts for fewer than ten pairs. Only HP has a fit on shuffled sequences here. Only protein20 has the fixed closed form. The gbmr4 table has no other draw for this search. Protein20 has no second seed for this search."
later = (
    "Black-edged grey circles show the automatic choice between a fitted line and the formula. Blue circles adjust the search area by score length. Brown circles apply the two-k-mer filter during fitting. Later measurements carry †. See the Part B table below for dates, settings and missing searches."
    if len(new)
    else ""
)


def start(n, title, marks, finding, files):
    print(
        f"\n## S{n}. {title}\n\n**What the marks are**\n\n{marks}\n\n**What to see**\n\n{finding}\n\n**Measured or computed, and from which table**\n\n{source}{files}\n"
    )


def table():
    print(
        "| Search or group | Cutoff | Queries | Found | Expected | Ratio |\n|---|---:|---:|---:|---:|---:|"
    )


def entry(name, c, q, n, e, v):
    print(f"| {name} | {c:g} | {int(q)} | {int(n)} | {e:.10g} | {v:.2f} |")


def add(r, c, suffix=""):
    entry(
        r.stem + suffix,
        c,
        r.n_queries,
        r.pairs_found,
        r.pairs_expected,
        r.found_over_expected,
    )


def end(msg):
    print("\n**Not measured**\n\n" + msg)


for n in [1, 2, 3]:
    if n == 1:
        start(
            1,
            "Shuffled yeast proteins produce fewer pairs than expected under the default fit.",
            f"{variants} {draw} {range_text} {common} Top marks use E ≤ 10 and bottom marks E ≤ 1. Read paired numbers in black then grey order and draws in seed order. Arrows indicate values outside the axis. "
            + later,
            "At E ≤ 10 the default ratios are 0.69 for HP, 0.72 for gbmr4 and 0.81 for protein20. HP reaches 0.98 with the rule `pair`. For protein20, one score point changes the expected count about 16-fold. At E ≤ 10 the closed form gives 0.23 against a computed reference of 0.34.",
            counts + again,
        )
    elif n == 2:
        start(
            2,
            "The ratio changes with the E-value cutoff.",
            f"{variants} {draw} The dashed grey line joins the computed expectations. Thin connecting lines join measurements from the same search. Small horizontal offsets separate searches at each cutoff. {range_text} {common} Arrows give values outside the axis. Parentheses give counts below ten. "
            + later,
            "From E ≤ 100 to E ≤ 0.1, the default HP ratio falls from 0.74 to 0.57. At E ≤ 0.1 the gbmr4 rule `pair` gives 1.26 from 24 pairs. Its search used every 32nd query and the default used every 16th.",
            counts + again,
        )
    else:
        start(
            3,
            "Short HP queries produce fewer matches per expected pair.",
            f"{variants} Thin lines join the same search across lengths in a–c. Marks have small horizontal offsets within a length group. {range_text} {common} In d, black circles on the left and right show E ≤ 10 and E ≤ 1. Daggers mark later measurements.",
            "At E ≤ 10 the HP default rises from 0.43 below 150 residues to 0.76 at 500 residues or more. Panel d uses a separate set of shuffled E. coli proteins. Cutting the long proteins into 100-residue pieces changes the ratio from 1.09 to 0.58.",
            counts
            + "Panel d uses `experiment-critic/cut_pieces_against_whole_proteins.csv`, columns `queries_are`, `queries`, `found_pairs`, `expected_pairs`, `found_over_expected`, `poisson95_low` and `poisson95_high`. Pieces from the same parent share its composition.",
        )
    table()
    for a in A + B:
        for t, q in runs(a).items():
            if n == 3 and t in ("auto", "area", "filter"):
                continue
            if n == 3:
                for g, r in series(q, True).iterrows():
                    add(r, 10, " " + g)
            else:
                for c in ([10, 1] if n == 1 else cuts):
                    add(series(q).loc[c], c)
        if n < 3 and a in A:
            for c in ([10, 1] if n == 1 else cuts[1:]):
                for r in draws(a, c).itertuples():
                    entry(
                        r.search + " " + r.refit,
                        c,
                        r.n_queries,
                        r.pairs_found,
                        r.pairs_expected,
                        r.found_over_expected,
                    )
    if n == 3:
        for r in read(
            "experiment-critic/cut_pieces_against_whole_proteins.csv"
        ).itertuples():
            entry(
                r.queries_are,
                r.cutoff,
                r.queries,
                r.found_pairs,
                r.expected_pairs,
                r.found_over_expected,
            )
    end(missing + " See Part B for the additional alphabets and flags.")
start(
    4,
    "The rule `pair` gives too many matches for reversed yeast proteins and membrane proteins.",
    f"{symbols} {range_text} {common} Upper and lower tracks show E ≤ 10 and E ≤ 1. Arrows give the off-axis values.",
    "At E ≤ 10, HP gives 0.77 for reversed yeast under the default rule and 1.40 under the rule `pair`. Among pairs without a shared annotation, the rule `region-scaled` gives 0.99 overall. It gives 1.90 when both proteins have a membrane segment. The rule `pair` gives 4.49 for those pairs.",
    counts
    + "For real queries, the three `homolog-labels/real*.hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv` files give `n_queries`, `found_not_loose`, `expected_not_loose` and `found_over_expected_not_loose`. The split uses `p3b/membrane_pairs_real_and_reversed.tsv` and its `both_membrane_` and `other_` columns for found, expected and ratio. Both membrane ranges use the supplied low95 and high95. Query counts refer to the full search.",
)
table()
for a, inds in zip(A, [range(6), [0, 2]]):
    for i in inds:
        for j, t in enumerate(rules):
            for c in (10, 1):
                result = fetch(a, i, j, c)
                if result:
                    v, _, _, n, e, q = result
                    entry(
                        names[a] + " " + rows[i].strip() + " " + key[t][2],
                        c,
                        q,
                        n,
                        e,
                        v,
                    )
end(
    "No HP random yeast search used the rule `region-scaled`. For gbmr4, only shuffled and reversed yeast were available for this comparison."
)
start(
    5,
    "Different calibration proteins change the fitted scale and slope.",
    "Black and teal circles show measured fits on database proteins and shuffled copies, respectively. Seed numbers identify the draw. The arrow marks a value below the reporting limit. An open grey circle gives the computed closed-form K. The dashed grey line gives the computed slope of 1.",
    "For HP on E. coli, K ranges from 0.0066 to 0.0171 across the four default draws. For protein20 on E. coli, the fitted slope ranges from 0.404 to 0.835. The closed-form K is 0.9282.",
    "The completed rows of `xC/calibrations.csv` supply `K` and `r_database` by setting, database and seed. The default rows of `fitted_constants_per_index.csv` supply `closed_form_K_computed`. These constants describe the fit. Later rows show the first seed on E. coli for each additional alphabet.",
)
end(
    "The completed rows include seed 2 only for HP on E. coli. Only that setting has shuffled fits in this table. Arrows on later slopes show values outside the axis."
)
start(
    6,
    "Whole raw scores separate the protein20 counts from the two predicted lines.",
    "Black circles count measured pairs. Open grey circles and the dashed line give the computed closed form. The indigo line gives the computed default fit at the database’s λ, the score conversion factor. kmerseek itself uses each region’s own λ. The dotted area marks incomplete counts. Zero counts cannot appear on the log axis.",
    "A raw score is the number of matches minus twice the number of mismatches. At score 7 or higher in panel a, 8,974 pairs give 0.74 of the 12,179 pairs predicted by the closed form. At score 9 or higher, 36 pairs remain compared with 45.9 from the closed form and 712 from the fitted line.",
    "In `protein20/protein20_pairs_by_raw_score_with_lines.csv`, the columns are `raw_score_at_least`, `pairs_found_measured`, `closed_form_pairs_in_source_table_computed` and `fitted_line_pairs_computed`. The cutoff below is the minimum raw score and expected means the closed form.",
)
table()
for r in read("protein20/protein20_pairs_by_raw_score_with_lines.csv").itertuples():
    e = r.closed_form_pairs_in_source_table_computed
    entry(
        r.stem,
        r.raw_score_at_least,
        r.n_queries,
        r.pairs_found_measured,
        e,
        r.pairs_found_measured / e,
    )
end(
    "The files retain only pairs with E ≤ 100 and at least two shared k-mers. Scores 5 and 6 therefore have incomplete counts."
)
start(
    7,
    "Random proteins show how calibration depends on length and whole score steps.",
    f"Black circles show measured counts divided by computed expectations. In c, black-edged grey circles show the new automatic protein20 control. It used 551 queries, compared with 4,403 for the original default. The random seeds also differ, so these measurements cannot isolate the effect of calibration. Open circles give agreement with the computed exact-run count in d. Lines join the same search. {range_text} {common} Arrows mark values below 0.10. A count in parentheses identifies fewer than ten pairs. Daggers mark later controls. The lower plots show cutoff on the left and length on the right.",
    "For random E. coli composition on both sides, HP gives 0.83 at E ≤ 10. The ratio ranges from 0.51 to 1.09 by query length. For protein20, the whole-score ratios at 6, 7 and 8 points are 0.98, 0.98 and 0.96. An earlier summary reported 0.99, 1.00 and 0.99 from a table outside the archive.",
    counts
    + "The first three columns follow the query and database compositions in their headings. The fourth uses the first pairing. Panel d divides measured regions by the computed number of exact runs, stretches without mismatches. It uses `protein20/kmerseek_files_by_raw_score.tsv`, columns `in_file_regions`, `exact_runs_without_mismatch_ends_counted` and `regions_over_exact_runs`. The final six rows count regions at the minimum score shown. A positive ratio below 0.005 rounds to 0.00. The lower panels use the four length groups from shortest to longest.",
)
table()
for a in A + B:
    for j in range(3):
        q = known(a, j)
        if q.empty:
            continue
        for c, r in series(q).iterrows():
            add(r, c)
        if j == 0:
            for g, r in series(q, True).iterrows():
                add(r, 10, " " + g)
for c, r in series(auto_control).iterrows():
    add(r, c)
for g, r in series(auto_control, True).iterrows():
    add(r, 10, " " + g)
for r in read("protein20/kmerseek_files_by_raw_score.tsv").itertuples():
    if r.kmerseek_output_file.startswith(
        "known.protein20"
    ) and r.raw_score_at_least in [6, 7, 8]:
        entry(
            r.kmerseek_output_file,
            r.raw_score_at_least,
            r.number_of_queries,
            r.in_file_regions,
            r.exact_runs_without_mismatch_ends_counted,
            r.regions_over_exact_runs,
        )
q = known("hp_pbotc_1st_ed2", 0)
if not q.empty:
    pooled = series(q).loc[10]
    short, long = series(q, True).iloc[0], series(q, True).iloc[-1]
    print(
        f"\nFor `hp_pbotc_1st_ed2` at E ≤ 10, the pooled ratio is {fmt(pooled)}. It ranges from {fmt(short)} below 150 residues to {fmt(long)} at 500 residues or more."
    )
end(
    "gbmr4 lacks both cross-species composition controls. See Part B for additional alphabets."
)
print("\n## Part B\n")
print(Path("tables/part_b_status.md").read_text().rstrip())
