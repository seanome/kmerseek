"""Write legends.md. Its numbers are read from tables/drawn_values/, which the figures write."""

import re

import pandas as pd
import style
from shared import NEW, ROOT, TABLES, part_b_alphabets, read

DECEMBER = "25 December 2026, kmerseek 0.6.1, commit `3eb942c`"
WORDS = {
    "ratio": "**Found over expected** is the number of query-target pairs whose lowest region "
             "E-value is at or below a cutoff, divided by cutoff × number of queries. 1 means the "
             "E-values are right. Below 1 they are too high (kmerseek understates its hits). Above "
             "1 they are too low.",
    "evalue": "An **E-value** is the number of chance matches expected with a score this good.",
    "HP": "**HP** is the kmerseek setting with the alphabet `hp_lehninger2` (two classes, "
          "hydrophobic and polar) and k-mers of 15 residues. `gbmr4` has four classes and k = 10. "
          "`protein20` is the 20 amino acids and k = 5.",
    "constants": "***K*** and ***r*<sub>database</sub>** are the two constants that turn a raw "
                 "score into an E-value. The **default fit** reads them from a line fitted to the "
                 "chance regions of 200 database proteins.",
    "closed": "The **closed form** computes *K* from the database's class shares and sets "
              "*r*<sub>database</sub> to 1. No line is fitted.",
    "rules": "A **rule** says from where the chance of two positions matching is counted. **The "
             "rule `pair`** counts it from the two whole proteins. **The rule `region-scaled`** "
             "counts it from each region's own matching positions, scaled by how alike the two "
             "proteins' class shares are. **The default rule** (`region-length-scaled`) does the "
             "same, and scales less as the region grows.",
    "draws": "A **calibration draw** is the random choice of 200 database proteins for the fit; a "
             "seed (1 to 4) names it.",
    "shuffled": "**Shuffled** proteins keep each protein's length and how often each pair of "
                "neighbouring residues occurs. They have no true relatives, so every pair found is "
                "a chance match.",
    "random": "**Random** proteins keep the lengths, and their residues are drawn one by one from a "
              "proteome's residue shares.",
}
MARK_WORDS = {k: w.removeprefix("measured: ").removeprefix("computed: ")
              for k, (_, w) in style.MARKS.items()} | {
    "closed line": "closed form", "fitted line": "line of the default fit"}


class Drawn:
    """The drawn values of one page; `r` quotes one and remembers it for the table."""

    def __init__(self, page):
        folder = TABLES / "drawn_values"
        self.page = page
        self.rows = pd.read_csv(folder / f"{page}.csv", dtype={"printed": str})
        self.key = (folder / f"{page}.key.txt").read_text().splitlines()
        self.rows["cited"] = self.rows.printed == "yes"

    def row(self, place, mark):
        pick = (self.rows.place == place) & (self.rows["mark"] == mark)
        if pick.sum() != 1:
            raise LookupError(f"{self.page}: {place}, {mark}: {pick.sum()} rows")
        self.rows.loc[pick, "cited"] = True
        return self.rows[pick].iloc[0]

    def r(self, place, mark="default"):
        row = self.row(place, mark)
        few = f" ({row.pairs_found:.0f})" if row.pairs_found <= 10 else ""
        return f"{row.drawn:.2f}{few}"

    def table(self):
        rows = self.rows[self.rows.cited & self.rows.pairs_found.notna()]
        lines = ["| Place in the figure | Mark | Ratio | Pairs found | Pairs expected | Queries |",
                 "|---|---|--:|--:|--:|--:|"]
        lines += [f"| {r.place} | {MARK_WORDS[r.mark]} | {r.drawn:.2f} | {r.pairs_found:,.0f} "
                  f"| {r.pairs_expected:,.10g} | {r.queries:,.0f} |" for r in rows.itertuples()]
        return "\n".join(lines)


def section(number, title, words, pages, see, sources, empty, notes=()):
    keys = []
    for page in pages:
        keys += [w for w in page.key if w not in keys]
    keys = [re.sub(r"\$r_\{\\mathrm\{database\}\}\$", "*r*<sub>database</sub>", k) for k in keys]
    keys = [k.replace("$K$", "*K*") for k in keys]
    out = [f"## Figure S{number}. {title}", "", "**What the marks are**", ""]
    out += [f"- {WORDS[w]}" for w in words]
    out += [f"- {k[0].upper()}{k[1:]}." for k in keys]
    out += [f"- {n}" for n in notes]
    out += ["", "**What to see**", "", " ".join(see), "",
            "**Measured or computed, and from which table**", ""]
    out += [f"- {s}" for s in sources]
    for page in pages:
        if (page.rows.cited & page.rows.pairs_found.notna()).any():
            head = f"Counts behind the numbers of {page.page}"
            out += ["", f"<details><summary>{head}</summary>", "", page.table(), "", "</details>"]
    out += ["", f"Every drawn value, printed or not, with its counts and its source row: "
            + ", ".join(f"`tables/drawn_values/{p.page}.csv`" for p in pages) + ".", "",
            "**Not measured**", ""]
    out += [f"- {e}" for e in empty]
    return "\n".join(out) + "\n"


def listed(names):
    names = [f"`{n}`" for n in names]
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def main():
    values = read("part_b_found_over_expected.csv")
    failed = read("part_b_not_run.csv")
    fits = read("part_b_fitted_constants.csv")
    new = read("new_calibrations.csv").set_index("flag")
    default = values[(values.fit == "default fit") & (values.query_length_group == "all")]
    others = [a for a, _ in part_b_alphabets()]
    at10 = default[(default.cutoff == 10) & default.alphabet.isin(others)]
    base = at10[at10.run == "base"].set_index("alphabet").found_over_expected
    known = at10[at10.run == "known"].set_index("alphabet").found_over_expected
    date = " and ".join(sorted(set(values.measured_on)))
    commit = " and ".join(sorted(set(values[values.fit == "default fit"].kmerseek_commit)))
    part_b = (f"† Part B, measured by this pull request: {date}, kmerseek 0.6.1, commit "
              f"`{commit}`. Queries: every 8th protein. `shuffle_fasta_2mer.py` made the shuffled "
              "ones (seed 1).")

    def why(run):
        d = failed[(failed.run == run) & (failed.fit == "default fit")
                   & failed.alphabet.isin(others)]
        out = []
        for words, group in d.groupby("written_in_figure", sort=False):
            meaning = {"not measured (no fit)":
                       "the index log says the chance regions of the 200 calibration proteins were too "
                       "few, or fell in too few score steps, to fit a line, so there is no default "
                       "calibration to test",
                       "not measured (not run)":
                       "no search was started, because the first index gave no fit"
                       }.get(words, words)
            out.append(f"{listed(group.alphabet)}, \"{words}\": {meaning}. The log's own words are "
                       "in `tables/part_b_not_run.csv`.")
        return out

    # Calibration 8 keeps the fitted line where its range holds 4 raw scores or more.
    by_line = fits[(fits.index_name == "default") & (fits.database == "E. coli")]
    spans = ((by_line.fit_x_high_nats - by_line.fit_x_low_nats)
             / by_line.closed_form_lambda_nats_per_score_point_computed)
    kept, switched = by_line.alphabet[spans >= 4], by_line.alphabet[spans < 4]
    keeps = ("It uses the closed form only where the range of the fitted line holds fewer than 4 "
             "raw scores, and keeps the fitted line elsewhere. HP and `gbmr4` keep the fitted line "
             "and `protein20` gets the closed form (`tables/part_b_logs/`, the files ending in "
             "`auto.log`).")

    calibrations = []
    for flag, (number, name, _) in NEW.items():
        r = new.loc[flag]
        if r.exists == "yes":
            calibrations.append(
                f"† Calibration {number} ({name}), measured by this pull request: {date}, branch "
                f"`{r.branch}`, commit `{r.commit}`, index flag `{flag}`."
                + (f" {keeps}" if number == 8 else ""))
        else:
            calibrations.append(f"Calibration {number} ({name}) is not shown: its branch is not in "
                                "the repository.")
    main_table = (f"Marks without †: measured, `found_over_expected_all_runs.csv`, column "
                  f"`found_over_expected`, {DECEMBER}.")
    row_b = "Marks with †: measured, `part_b_found_over_expected.csv`, same columns."
    ranges = "95% ranges: computed, (found ± 1.96 × √found) / expected."

    hp_base = values[(values.fit == "default fit") & (values.query_length_group == "all")
                     & (values.alphabet == "hp_lehninger2") & (values.run == "base")
                     & (values.cutoff == 10)].found_over_expected.item()
    a, b, c = Drawn("S1a"), Drawn("S1b"), Drawn("S1c")
    every = read("part_b_by_calibration.csv")
    every = every[(every.cutoff == 10) & (every.query_length_group == "all")].pivot(
        index="alphabet", columns="calibration", values="found_over_expected").dropna()
    near = ((every >= 0.8) & (every <= 1.25)).sum()
    low = base[base < 0.8]
    figures = [section(
        1, "Found over expected for every alphabet under every calibration tried.",
        ("evalue", "ratio", "HP", "constants", "rules", "closed", "draws", "shuffled"), (a, b, c),
        [f"HP with the default calibration finds {a.r('HP, 1. default, E ≤ 10')} of the pairs its "
         f"E-values promise at E ≤ 10 and {a.r('HP, 1. default, E ≤ 1')} at E ≤ 1.",
         f"The rule `pair` brings HP to {a.r('HP, 4. the rule `pair`, E ≤ 10', 'pair')}, but "
         "Figure S4 shows why it cannot be used.",
         "The three new calibrations hardly move HP at E ≤ 10: they read "
         + ", ".join(a.r(f"HP, {n}. {name}, E ≤ 10", mark) for n, name, mark in NEW.values())
         + f", and the default on the same new shuffled queries reads {hp_base:.2f}. "
         "Calibration 8 keeps the fitted line for HP, so it is the default again and not a test of "
         "the closed form on HP.",
         f"Of the {len(base)} other alphabets that could be measured, {len(low)} are below 0.8 at "
         f"E ≤ 10; the lowest are "
         + ", ".join(f"`{n}` ({v:.2f})" for n, v in base.nsmallest(3).items()) + ".",
         f"S1c: at E ≤ 10, the fit on shuffled sequences puts {near['shuffled']} of {len(every)} "
         f"alphabets between 0.8 and 1.25, and the default puts {near['default']}. The queries "
         "here are shuffled proteins too, so this comparison favours that fit. With it, "
         "`hp_lehninger_hpc3` and `hp_pbotc_1st_ed_hpc3` go above 1.25 at E ≤ 1: "
         + c.r("hp_lehninger_hpc3, shuffled, E ≤ 1", "shuffled fit") + " and "
         + c.r("hp_pbotc_1st_ed_hpc3, shuffled, E ≤ 1", "shuffled fit") + "."],
        [main_table,
         "Calibration 7: computed by scoring the measured rows again with the fits of seeds 2, 3 "
         "and 4, `experiment-critic/found_over_expected_under_other_draws.csv`.",
         "Open circles: computed, `comparisons/overview_by_setting_query_kind_rule_fit.csv`, column "
         "`model_step_factor`. Calibration 8 has the same *K* (0.93) and *r*<sub>database</sub> (1) "
         "for `protein20`, so the same circle is drawn there.",
         ranges, row_b, "S1c: measured, `part_b_by_calibration.csv`, column `found_over_expected`; the "
         "columns `rule`, `fit`, `min_shared_kmers` and `kmerseek_commit` say what was run.",
         part_b, *calibrations],
        ["S1a: calibrations 2 and 3 for the entries marked so, and calibration 7 for `gbmr4`: no "
         "search was run on 25 December 2026.",
         "S1c: `cys2` was run with the default only. Calibration 3 (closed form) belongs to "
         "`protein20`, and calibration 7 (draws) was not run. The other six alphabets with no fit "
         "have numbers only under calibration 8, which fits no line for them. Reasons: "
         "`tables/part_b_by_calibration_not_run.csv`.", *why("base")],
        ["The upper mark of each strip is E ≤ 10 and the lower mark is E ≤ 1.",
         f"S1c, calibration 8: of the {len(by_line)} alphabets with a default fit, only "
         f"{listed(switched)} get the closed form. The other {len(kept)} keep the fitted line, and "
         "their numbers are the default's.",
         "`protein20` with the closed form: right E-values would read "
         f"{a.r('protein20, 3. closed form, E ≤ 10', 'formula')}, not 1, because its raw "
         "scores are whole numbers and one score point changes the E-value 16-fold.",
         "Calibrations 1 to 7 use the shuffled queries of 25 December. Calibrations 8 to 10 use a "
         "new shuffle, so compare them with the new default, not with calibration 1.",
         "A number in brackets after a ratio is the count of pairs found, given when it is 10 or "
         "fewer."])]

    s = Drawn("S2")
    figures.append(section(
        2, "Found over expected against the E-value cutoff.",
        ("evalue", "ratio", "HP", "constants", "rules", "closed", "draws", "shuffled"), (s,),
        ["`gbmr4` with the default calibration reads "
         + ", ".join(s.r(f"gbmr4, 1. default, E ≤ {c}") for c in ("100", "10", "1", "0.1"))
         + " at cutoffs 100, 10, 1 and 0.1 (the last from 25 pairs).",
         "The rule `pair` rises from "
         + s.r("gbmr4, 4. the rule `pair`, E ≤ 100", "pair") + " to "
         + s.r("gbmr4, 4. the rule `pair`, E ≤ 0.1", "pair")
         + " (24 pairs) and gets a red ring.",
         "HP with the default calibration falls slowly: "
         + ", ".join(s.r(f"HP, 1. default, E ≤ {c}") for c in ("100", "10", "1", "0.1")) + ".",
         "`protein20` with its default fit swings from "
         + s.r("protein20, 1. default, E ≤ 10") + " to " + s.r("protein20, 1. default, E ≤ 1")
         + " between two neighbouring cutoffs."],
        [main_table,
         "Short level lines: computed, `experiment-critic/found_over_expected_under_other_draws.csv`.",
         "Open circles: computed, `comparisons/overview_by_setting_query_kind_rule_fit.csv`, column "
         "`model_step_factor`, for the default rule with the closed form.",
         ranges, row_b, part_b, *calibrations],
        ["Panels a to c: calibrations 2 and 3 where a panel has no such mark, and calibration 7 for "
         "`gbmr4`.", *why("base")],
        ["In panel d a number printed inside a panel belongs to a mark below 0.1. Its pair count "
         "is in the count table.",
         "Marks of one search are joined by a thin line. Searches are set side by side at each "
         "cutoff so that marks do not hide each other.",
         "A value outside 0.1 to 4 sits at the edge with an arrow and its number."]))

    s = Drawn("S3")
    groups = ("under 150", "150-299", "300-499", "500+")
    figures.append(section(
        3, "Found over expected by query length, at E ≤ 10.",
        ("evalue", "ratio", "HP", "constants", "rules", "closed", "shuffled"), (s,),
        ["Short queries are the most understated. HP with the default calibration reads "
         + ", ".join(s.r(f"HP, 1. default, {g}") for g in groups)
         + " from the shortest group to the longest.",
         "The rule `pair` makes this steeper: "
         + ", ".join(s.r(f"HP, 4. the rule `pair`, {g}", "pair") for g in groups) + ".",
         "Panel d cuts long shuffled proteins into pieces. The uncut proteins read "
         f"{s.r('HP, whole, 500+ (uncut), E ≤ 10')} at E ≤ 10 and "
         f"{s.r('HP, whole, 500+ (uncut), E ≤ 1')} at E ≤ 1. Their 100-residue pieces read "
         f"{s.r('HP, 100-residue pieces, E ≤ 10')} and {s.r('HP, 100-residue pieces, E ≤ 1')}.",
         "The same residues in shorter queries read lower, so query length itself lowers the ratio."],
        [main_table + " Rows by `query_length_group`.",
         "Panel d: measured, `experiment-critic/cut_pieces_against_whole_proteins.csv`, column "
         f"`found_over_expected`, {DECEMBER}. Its ranges are that file's `poisson95_low` and "
         "`poisson95_high`.",
         "Ranges in the other panels: computed, (found ± 1.96 × √found) / expected.",
         row_b, part_b, *calibrations],
        ["Panels a to c: calibrations 2 and 3 where a panel has no such mark.",
         "Panel d: only HP with the default calibration was cut into pieces.", *why("base")],
        ["Series are offset a little sideways inside each length group so that marks do not hide "
         "each other. The offset has no meaning.",
         "In panel d the left mark of each two is E ≤ 10 and the right one E ≤ 1.",
         "In panel e a number printed inside a panel belongs to a mark below 0.1. Its pair count "
         "is in the count table.",
         "In panel e the ticks 150, 300 and 500 are the borders between the same four length "
         "groups."]))

    s = Drawn("S4")
    rev = "HP, reversed real yeast, E ≤ 10"
    mem = "HP, of those: pairs of two membrane proteins, E ≤ {}"
    figures.append(section(
        4, "Kinds of query under the three rules for the chance match rate.",
        ("evalue", "ratio", "HP", "constants", "rules", "shuffled"), (s,),
        [f"On shuffled yeast the rule `pair` looks right. On reversed real yeast it reads "
         f"{s.r(rev, 'pair')} where the default rule reads {s.r(rev)} and the rule `region-scaled` "
         f"{s.r(rev, 'scaled')}.",
         f"Pairs of two membrane proteins with no shared annotation read "
         f"{s.r(mem.format(10), 'pair')} at E ≤ 10 and {s.r(mem.format(1), 'pair')} at E ≤ 1 under "
         "the rule `pair`: its E-values are several times too low there.",
         f"The rule `region-scaled` also fails for them: {s.r(mem.format(10), 'scaled')} and "
         f"{s.r(mem.format(1), 'scaled')}. The default rule reads {s.r(mem.format(10))} and "
         f"{s.r(mem.format(1))}."],
        ["Shuffled, random and reversed queries: measured, `found_over_expected_all_runs.csv`, "
         f"{DECEMBER}.",
         "Real yeast, pairs with no shared annotation: measured, "
         "`homolog-labels/real.hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv` and the files "
         "`realpair` and `realscaled` beside it, column `found_over_expected_not_loose`.",
         "The two groups of those pairs: measured, `p3b/membrane_pairs_real_and_reversed.tsv`, "
         "columns `both_membrane_found_over_expected` and `other_found_over_expected`. The ranges "
         "of the membrane pairs are that file's `both_membrane_low95` and `both_membrane_high95`. "
         "Expected pairs there are the file's own, for that group of pairs only.",
         ranges.replace("95% ranges", "Other 95% ranges")],
        ["HP, random queries, the rule `region-scaled`: no search was run.",
         "`gbmr4`: only shuffled and reversed queries were searched.",
         "The 21 other alphabets are not in this figure."],
        ["**Reversed** proteins are real proteins read back to front. **No shared annotation** "
         "leaves out every pair that the report's loosest check of shared annotation marked as "
         "possible relatives (the columns ending in `not_loose`).",
         "In each row the three upper marks are E ≤ 10 and the three lower marks E ≤ 1."]))

    s = Drawn("S5")
    k = s.rows.set_index("place").drawn
    e = "HP on E. coli, seed {}, {}"
    p = "protein20 on E. coli, seed {}, r_database"
    fitted = fits[(fits.index_name == "default") & (fits.database == "E. coli")
                  & fits.alphabet.isin(others)].set_index("alphabet").r_database.astype(float)
    no_fit = [n for n in others if n not in fitted.index]
    figures.append(section(
        5, "Fitted *K* and *r*<sub>database</sub> across calibration draws, against the closed form.",
        ("evalue", "HP", "constants", "closed", "draws"), (s,),
        ["HP is steady: on E. coli, seeds 1, 3 and 4 give *K* "
         + ", ".join(f"{k[e.format(n, 'K')]:.4f}" for n in (1, 3, 4))
         + " and *r*<sub>database</sub> "
         + ", ".join(f"{k[e.format(n, 'r_database')]:.3f}" for n in (1, 3, 4))
         + f" (closed-form *K*: {k['HP on E. coli, closed-form K']:.4f}).",
         "`protein20` is not: the same three seeds give *r*<sub>database</sub> "
         + ", ".join(f"{k[p.format(n)]:.3f}" for n in (1, 3, 4))
         + f" (closed-form *K*: {k['protein20 on E. coli, closed-form K']:.4f}).",
         "Among the other alphabets the lowest *r*<sub>database</sub> are "
         + ", ".join(f"`{n}` ({v:.3f})" for n, v in fitted.nsmallest(3).items())
         + ". The closed form has 1."],
        [f"Rows of the three settings: measured, `xC/calibrations.csv`, {DECEMBER}.",
         "Open circles: computed by kmerseek, column `closed_form_K_computed` of "
         "`fitted_constants_per_index.csv`, and of `part_b_fitted_constants.csv` for rows with †.",
         "Rows with †: measured, `part_b_fitted_constants.csv`, seed 1, database E. coli. "
         + part_b.removeprefix("† ")],
        [(f"{listed(no_fit)}: no fitted constants. " if no_fit else "")
         + "The reason per alphabet is in `tables/part_b_not_run.csv`.",
         "Draws other than those numbered were not made. Seed 4 of `protein20` on E. coli printed "
         "*K* only as \"below 0.00005\"."],
        ["The small numbers are seeds. Marks of the fit on shuffled sequences sit a little lower so "
         "that they do not hide the others. The height has no meaning."]))

    s = Drawn("S6")

    def count(score, mark, queries="yeast"):
        row = s.row(f"shuffled {queries} queries, E. coli database, S ≥ {score}", mark)
        return f"{row.drawn:,.1f}" if row.drawn < 100 and row.drawn % 1 else f"{row.drawn:,.0f}"

    at7 = "shuffled yeast queries, E. coli database, S ≥ 7"
    share = s.row(at7, "default").drawn / s.row(at7, "closed line").drawn

    def own(score, mark):
        return count(score, mark, "E. coli")

    queries = s.rows.groupby(s.rows.place.str.split(", S").str[0], sort=False).queries.first()
    figures.append(section(
        6, "`protein20`: pairs by whole raw score, against the closed form and the fitted line.",
        ("evalue", "constants", "closed", "shuffled"), (s,),
        [f"In panel a, at raw score 7 or more, {count(7, 'default')} pairs were found. The closed "
         f"form gives {count(7, 'closed line')} and the fitted line {count(7, 'fitted line')}.",
         f"At 9 or more, {count(9, 'default')} were found; the closed form gives "
         f"{count(9, 'closed line')} and the fitted line {count(9, 'fitted line')}.",
         "So the closed form follows the counts and the fitted line is too shallow. Found over the "
         f"closed form at 7 or more is {share:.2f}.",
         "Panel c has more pairs than the closed form at high scores: at 9 or more, "
         f"{own(9, 'default')} against {own(9, 'closed line')}. The tables do not say why."],
        ["All from `protein20/protein20_pairs_by_raw_score_with_lines.csv`, " + DECEMBER + ".",
         "Measured: `pairs_found_measured`. Computed: "
         "`closed_form_pairs_in_source_table_computed` and `fitted_line_pairs_computed`.",
         "The indigo line is computed at the database's λ, the size in nats of one score point. "
         "kmerseek itself uses each region's own λ, so this is not kmerseek's E-value of any one "
         "region.",
         "Queries: " + "; ".join(f"{n}, {q:,.0f}" for n, q in queries.items()) + "."],
        ["Nothing is empty. A count of 0 pairs is not drawn, because a log axis has no 0: panels a "
         "and b at raw scores 11 and 12."],
        ["A **raw score** is the number of matching positions less 2 per mismatch.",
         "Dotted area: at raw scores 5 and 6 the count of measured pairs is incomplete."]))

    a, b = Drawn("S7a"), Drawn("S7b")
    cut = ("100", "10", "1", "0.1")
    hp_known = default[(default.alphabet == "hp_lehninger2") & (default.cutoff == 10)]
    hp_known = hp_known.set_index("run")
    figures.append(section(
        7, "Random proteins against a random database, where the answer should be 1.",
        ("evalue", "ratio", "HP", "constants", "random"), (a, b),
        ["HP reads " + ", ".join(a.r(f"HP, pairing 1, E ≤ {c}") for c in cut)
         + " at cutoffs 100, 10, 1 and 0.1, and "
         + ", ".join(a.r(f"HP, pairing 1 by query length, {g}") for g in groups)
         + " from the shortest queries to the longest.",
         "`gbmr4` reads " + ", ".join(a.r(f"gbmr4, pairing 1, E ≤ {c}") for c in cut)
         + ". `protein20` with its default fit reads "
         + ", ".join(a.r(f"protein20, pairing 1, E ≤ {c}") for c in cut) + ".",
         "Counted by whole raw score, `protein20` regions match the exact runs: "
         + ", ".join(a.r(f"protein20, pairing 1, by whole raw score, S ≥ {n}") for n in (6, 7, 8))
         + ", so the counting is right and the fitted line is off.",
         f"The other alphabets read {known.min():.2f} to {known.max():.2f} at E ≤ 10."],
        [f"S7a: measured, `found_over_expected_all_runs.csv`, rows with `run` = `known`, {DECEMBER}.",
         "By whole raw score: `protein20/kmerseek_files_by_raw_score.tsv`, column "
         "`regions_over_exact_runs`, a measured count of regions over a computed count of exact "
         "runs. In the count table its two columns are those two counts. The open circles are that "
         "computed count over itself, 1.",
         "An earlier summary gives 0.99, 1.00, 0.99 for the same comparison, from a table that is "
         "not in the zip. The zip's numbers are drawn.",
         ranges, "S7b: measured, `part_b_found_over_expected.csv`, rows with `run` = `known`. "
         + part_b.replace("† ", "") + " Random queries: seed 1. Random database: seed 2.",
         f"Check on Part B: HP was measured again the same way and reads "
         f"{hp_known.found_over_expected['known']:.2f} here "
         f"({hp_known.pairs_found['known']:,} of 5,510) against 0.83 on 25 December, and "
         f"{hp_known.found_over_expected['base']:.2f} on shuffled yeast "
         f"({hp_known.pairs_found['base']:,} of 7,590) against 0.69. The random proteins and the "
         "shuffle are new draws, and every 8th protein of a file in another order picks other "
         "yeast proteins: 119 of them are under 150 residues, against 105 in December."],
        ["`gbmr4` was searched only in the first pairing.",
         "The other alphabets were searched only in the first pairing.", *why("known")],
        ["The ticks 150, 300 and 500 are the borders between the four query-length groups.",
         "A **region** is one matched stretch. An **exact run** is a stretch of matching positions "
         "with no mismatch."]))

    head = ("# Legends of Figures S1 to S7: are kmerseek's E-values right?\n\n"
            "`scripts/legends.py` writes this file, and `make` runs it. Its numbers are read from "
            "the values the figures draw.\n")
    (ROOT / "legends.md").write_text(head + "\n" + "\n".join(figures))


if __name__ == "__main__":
    main()
