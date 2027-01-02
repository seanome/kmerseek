"""S7a, S7b: the control with a known answer, random proteins against a random database."""

from functools import partial

import numpy as np
import style
from S2_by_cutoff import small_grid
from shared import (CUTOFFS, DECEMBER, GROUPS, LENGTH, MAIN, Sheet, Value, _main, _value, check,
                    cutoff_axis, length_axis, one, part_b, read)

ECOLI, YEAST = "random, E. coli composition", "random, yeast composition"
PAIRINGS = (("ecoli", ECOLI), ("yeast", ECOLI), ("ecoli", YEAST))
NAMES = {"ecoli": "E. coli", "yeast": "yeast", ECOLI: "E. coli", YEAST: "yeast"}
RAW = "protein20/kmerseek_files_by_raw_score.tsv"
RAW_FILES = ("known.protein20.ecoli_iidq.ecoli_iid.parquet",
             "known.protein20.yeast_iidq.ecoli_iid.parquet")


def known(alphabet, species, database, cutoff, group="all"):
    d = _main
    d = d[(d.run == "known") & (d.alphabet == alphabet) & (d.query_species == species)
          & (d.database == database) & (d.query_length_group == group)
          & np.isclose(d.cutoff, cutoff)]
    return _value(one(d, (alphabet, cutoff)), MAIN) if len(d) else None


def by_raw_score(name):
    d = read(RAW, comment="#")
    d = d[(d.kmerseek_output_file == name) & d.raw_score_at_least.isin([6, 7, 8])]
    return [(r.raw_score_at_least,
             Value(r.regions_over_exact_runs, r.in_file_regions,
                   r.exact_runs_without_mismatch_ends_counted, r.number_of_queries, RAW))
            for r in d.itertuples()]


def joined(sheet, ax, values, where):
    sheet.join(ax, [(n, v.ratio) for n, (_, v) in enumerate(values)], "default")
    for n, (label, v) in enumerate(values):
        sheet.mark(ax, "default", n, v, where=f"{where}, {label}")


def december_page():
    top, width, high, left, step = 1.55, 1.3, 1.3, 0.85, 1.56
    sheet = Sheet("S7a", 8.75)
    sheet.title("Random proteins against a random database: the answer should be 1")
    for column, (species, database) in enumerate(PAIRINGS):
        sheet.text(left + column * step, top - 0.08,
                   f"random {NAMES[species]}-\ncomposition queries,\nrandom {NAMES[database]}-\n"
                   "composition database", va="bottom")
    sheet.text(left + 3 * step, top - 0.08, "by query length at $E$ ≤ 10\n(queries and database "
               "of\nthe first column)", va="bottom")
    for row, (alphabet, label) in enumerate(DECEMBER.items()):
        y = top + row * (high + 0.36)
        font = {} if label == "HP" else {"font": style.MONO}
        sheet.text(0.08, y - 0.02, label, va="bottom", **font)
        for column in range(4):
            ax = sheet.axes(left + column * step, y, width, high)
            sheet.ratio_axis(ax, title=column == 0)
            ax.tick_params(labelleft=column == 0)
            last = row == 2
            if column < 3:
                cutoff_axis(ax, title=False)
                values = [(f"E ≤ {c}", known(alphabet, *PAIRINGS[column], c)) for c in CUTOFFS]
            else:
                length_axis(ax, title=False, borders=True)
                values = [(g, known(alphabet, *PAIRINGS[0], 10, g)) for g in GROUPS]
            if last:
                ax.set_xlabel("E-value cutoff\n(expected chance regions)" if column < 3
                              else LENGTH)
            if not all(v for _, v in values):
                sheet.not_measured(ax, height=0.3)
                continue
            place = f"pairing {column + 1}" if column < 3 else "pairing 1 by query length"
            joined(sheet, ax, values, f"{label}, {place}")
    sheet.edge_numbers(pad=17)
    y = top + 3 * (high + 0.36) + 0.55
    sheet.text(0.08, y - 0.09, "protein20", va="bottom", font=style.MONO)
    sheet.text(left, y - 0.09, "by whole raw score: regions found over exact runs counted",
               va="bottom")
    for column, name in enumerate(RAW_FILES):
        ax = sheet.axes(left + column * step, y, width, high - 0.15)
        sheet.ratio_axis(ax, title=False, labels=(0.1, 0.25, 0.5, 0.8, 1.25, 2, 4))
        ax.tick_params(labelleft=column == 0)
        if column == 0:
            ax.set_ylabel("found over counted (ratio)")
        values = by_raw_score(name)
        ax.set_xlim(-0.5, 2.5)
        ax.set_xticks(range(3), [s for s, _ in values])
        ax.set_xlabel("raw score $S$ at least\n(score points)")
        for n in range(3):
            sheet.mark(ax, "formula", n, Value(1.0, source="the computed count over itself"),
                       where=f"protein20, pairing {column + 1}, S ≥ {values[n][0]}",
                       show_range=False)
        joined(sheet, ax, [(f"S ≥ {s}", v) for s, v in values],
               f"protein20, pairing {column + 1}, by whole raw score")
    sheet.key(0.3, 2, {"formula": "computed: right value by whole raw score"})
    sheet.save()
    for alphabet, label in DECEMBER.items():
        got = [known(alphabet, *PAIRINGS[0], c) for c in CUTOFFS]
        check("S7", f"{label} at 100, 10, 1, 0.1", ", ".join(f"{v.ratio:.2f}" for v in got)
              + f" (E ≤ 10: {got[1].found:.0f} of {got[1].expected:.0f})")
    check("S7", "HP by query length", ", ".join(
        f"{known('hp_lehninger2', *PAIRINGS[0], 10, g).ratio:.2f}" for g in GROUPS))
    check("S7", "protein20 by whole raw score 6, 7, 8", ", ".join(
        f"{v.ratio:.2f}" for _, v in by_raw_score(RAW_FILES[0])))


def part_b_page():
    sheet = Sheet("S7b", 8.15)
    sheet.title("The same control for the other alphabets, first pairing only")
    for top, letter, words, values, axis, axis_title in (
            (1.3, "a", "by E-value cutoff",
             lambda a: [(f"E ≤ {c}", part_b(a, "known", c)) for c in CUTOFFS], cutoff_axis,
             "E-value cutoff (expected chance regions)"),
            (4.9, "b", "by query length at E ≤ 10",
             lambda a: [(g, part_b(a, "known", 10, g)) for g in GROUPS],
             partial(length_axis, borders=True), LENGTH)):
        sheet.panel(0.08, top - 0.32, letter, words)
        small_grid(sheet, top + 0.08, values, axis, run="known")
        sheet.text(3.7, top + 3.02, axis_title, ha="center")
        sheet.text(0.08, top + 1.4, "found over expected (ratio)", rotation=90, va="center")
    sheet.key(0.3, 2)
    sheet.save()


if __name__ == "__main__":
    december_page()
    part_b_page()
