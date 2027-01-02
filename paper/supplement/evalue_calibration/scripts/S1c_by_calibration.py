"""S1c: the alphabets of S1b and HP, one column per calibration. Reads part_b_by_calibration.csv,
written by part_b/collect_by_calibration.py."""

import numpy as np
import style
from shared import RATIO, Sheet, Value, code, part_b_alphabets, read

TABLE = "part_b_by_calibration.csv"
COLUMNS = (  # name in the table, heading, mark
    ("default", "1. default", "default"),
    ("shuffled", "2. fit on\nshuffled", "shuffled fit"),
    ("pair", "4. rule\n`pair`", "pair"),
    ("scaled", "5. rule\n`region-`\n`scaled`", "scaled"),
    ("mink1", "6. one shared\nk-mer", "one k-mer"),
    ("auto", "8. automatic\nclosed form", "auto"),
    ("area", "9. search area\nby length", "area"),
    ("filter", "10. k-mer filter\nin the fit", "filter"),
)
TRACKS = ((10, 0.74), (1, 0.26))


def value(table, alphabet, calibration, cutoff):
    d = table[(table.alphabet == alphabet) & (table.calibration == calibration)
              & np.isclose(table.cutoff, cutoff) & (table.query_length_group == "all")]
    if d.empty:
        return None
    if len(d) != 1:
        raise LookupError(f"{alphabet}, {calibration}, {cutoff}: {len(d)} rows")
    r = d.iloc[0]
    return Value(r.found_over_expected, r.pairs_found, r.pairs_expected, r.n_queries,
                 f"{TABLE}, {alphabet}, {calibration}")


def main():
    table = read(TABLE)
    alphabets = [("hp_lehninger2", 15), *part_b_alphabets()]
    measured = [a for a in alphabets if a[0] in set(table.alphabet)]
    empty = [a for a, _ in alphabets if a not in set(table.alphabet)]
    top, left, wide = 1.78, 1.62, 0.67
    row_height = min(0.35, 6.45 / len(measured))
    sheet = Sheet("S1c", top + len(measured) * row_height + (0.75 if empty else 0.45))
    sheet.title("Found over expected by alphabet (rows) and calibration (columns)")
    sheet.text(0.08, top - 0.05, "alphabet", va="bottom")
    sheet.text(1.5, top - 0.05, "$k$", va="bottom", ha="right")
    for column, (_, heading, _) in enumerate(COLUMNS):
        sheet.text(left + column * wide, top - 0.05, code(heading), va="bottom",
                   linespacing=1.05)
    for row, (alphabet, k) in enumerate(measured):
        y = top + row * row_height
        name = "HP (hp_lehninger2)" if alphabet == "hp_lehninger2" else alphabet
        sheet.text(0.08, y + row_height / 2, name.replace("hp_lehninger_c_nonpolar2",
                                                "hp_lehninger_c_\nnonpolar2"),
                   va="center", font=style.MONO)
        sheet.text(1.5, y + row_height / 2, str(k), va="center", ha="right")
        for column, (calibration, _, mark) in enumerate(COLUMNS):
            ax = sheet.axes(left + column * wide, y + 0.11, wide - 0.09, row_height - 0.15)
            values = [value(table, alphabet, calibration, c) for c, _ in TRACKS]
            sheet.ratio_axis(ax, "x", (0.1, 1), title=False, lines=all(values))
            ax.set_ylim(0, 1)
            ax.set_yticks([])
            ax.spines["left"].set_visible(False)
            ax.tick_params(labelbottom=row == len(measured) - 1)
            if not all(values):
                sheet.not_measured(ax, across=0.47)
                continue
            for (cutoff, height), v, x in zip(TRACKS, values, (0.02, 0.54)):
                sheet.mark(ax, mark, height, v, "x",
                           f"{alphabet}, {calibration}, E ≤ {cutoff}", edge_text=None)
                sheet.text(left + column * wide + x * (wide - 0.09), y + 0.115,
                           f"{v.ratio:.2f}", va="bottom")
    bottom = top + len(measured) * row_height
    sheet.text(left + 4 * wide, bottom + 0.13, RATIO, ha="center")
    if empty:
        sheet.text(0.08, bottom + 0.35, "Not measured under any calibration: "
                   + ", ".join(empty) + ".")
    sheet.text(0.08, 1.24, "In each strip the left number and the upper mark are $E$ ≤ 10; the "
               "right number and the lower mark are $E$ ≤ 1. Every value was measured by this pull request.")
    sheet.key(0.3, 2)
    sheet.save()


if __name__ == "__main__":
    main()
