"""S1a: every calibration for the three alphabets of 25 December 2026. S1b: part B alphabets."""

import math

import style
from shared import (BASE, CALIBRATIONS, DECEMBER, RATIO, Sheet, check, code, draws,
                    new_calibrations, part_b, part_b_alphabets, december, step_factor, why_not)

TRACKS = ((10, 0.74), (1, 0.26))
FEW_LABELS = (0.1, 0.25, 0.5, 1, 2, 4)
# The computed right value belongs to searches with the closed-form K and r_database 1. Under
# protein20 the automatic closed form uses those too (part_b_fitted_constants.csv).
STEP_RUN = {"closed": "kak093", "closed pair": "pairrule093", "closed scaled": "regionscaled093",
            "auto": "kak093"}


def strip(sheet, ax, lines=True):
    sheet.ratio_axis(ax, "x", FEW_LABELS, title=False, lines=lines)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)


def december_entries(number, name, mark, alphabet):
    """What one entry holds: {cutoff: [(mark, value), ...]}."""
    if number == 7:
        return {c: [("draw", v) for _, v in draws(alphabet, c)] for c, _ in TRACKS}
    if number > 7:
        code_name = next(k for k, v in DECEMBER.items() if v == alphabet)
        found = {c: part_b(code_name, "base", c, fit=name) for c, _ in TRACKS}
        return {c: [(mark, v)] if v else [] for c, v in found.items()}
    searches = next(s for n, _, s in CALIBRATIONS if n == number)
    return {c: [(m, december(stem, c)) for m, stem in searches.get(alphabet, ())]
            for c, _ in TRACKS}


def overview():
    columns = [(n, name, None) for n, name, _ in CALIBRATIONS]
    columns += [(7, "calibration draws", None), *new_calibrations()]
    per_bank = 4
    banks = math.ceil(len(columns) / per_bank)
    left, row_height, bank_height = 0.95, 0.5, 2.3
    wide = (style.WIDTH - left - 0.02) / per_bank
    strip_width = wide - 0.5
    sheet = Sheet("S1a", 1.6 + banks * bank_height)
    sheet.title("Found over expected for three alphabets under every calibration tried")
    for i, (number, name, mark) in enumerate(columns):
        bank, column = divmod(i, per_bank)
        x, top = left + column * wide, 1.92 + bank * bank_height
        dagger = f" {style.DAGGER}" if number > 7 else ""
        sheet.text(x, top - 0.06, code(f"{number}. {name}{dagger}").replace(
            "search area by ", "search area by\n").replace("the search's ", "the\nsearch's "),
            va="bottom")
        for row, alphabet in enumerate(BASE):
            y = top + row * row_height
            if column == 0:
                font = {} if alphabet == "HP" else {"font": style.MONO}
                sheet.text(0.08, y + row_height / 2 - 0.03, alphabet, va="center", **font)
            entries = december_entries(number, name, mark, alphabet)
            ax = sheet.axes(x, y, strip_width, row_height - 0.07)
            measured = any(entries.values())
            strip(sheet, ax, lines=measured)
            if not measured:
                sheet.not_measured(ax)
                if row < len(BASE) - 1:
                    ax.set_axis_off()
            ax.tick_params(labelbottom=row == len(BASE) - 1)
            for cutoff, height in TRACKS:
                if column == 0 and row == 0:
                    ax.text(-0.03, height, f"$E$ ≤ {cutoff}", transform=ax.transAxes,
                            ha="right", va="center")
                for j, (kind, value) in enumerate(entries[cutoff]):
                    where = f"{alphabet}, {number}. {name}, E ≤ {cutoff}"
                    two = number != 7 and len(entries[cutoff]) == 2
                    y_mark = height + ((0.12, -0.12)[j] if two else 0)
                    if kind in STEP_RUN and alphabet == "protein20":
                        sheet.mark(ax, "formula", y_mark, step_factor(STEP_RUN[kind]), "x",
                                   where, False)
                    sheet.mark(ax, kind, y_mark, value, "x", where, kind != "draw",
                               edge_text="inside" if kind == "draw" else None)
                    if number != 7:
                        ax.text(1.05, y_mark, value.text(), transform=ax.transAxes, va="center")
        if column == 0:
            shown = min(per_bank, len(columns) - bank * per_bank)
            sheet.text(left + (shown * wide - 0.5) / 2, top + 3 * row_height + 0.13, RATIO,
                       ha="center")
    if new_calibrations():
        sheet.use("dagger")
    sheet.key(0.3, 2, {m: f"{style.MARKS[m][1]} {style.DAGGER}"
                       for _, _, m in new_calibrations()})
    sheet.save()
    for name, alphabet, number in (
            ("HP default", "HP", 1), ("HP fit on shuffled", "HP", 2), ("HP pair", "HP", 4),
            ("HP region-scaled", "HP", 5), ("HP one shared k-mer", "HP", 6),
            ("gbmr4 default", "gbmr4", 1), ("protein20 default", "protein20", 1),
            ("protein20 closed form", "protein20", 3)):
        for cutoff in (10, 1):
            _, v = december_entries(number, "", "", alphabet)[cutoff][0]
            check("S1", f"{name}, E ≤ {cutoff}",
                  f"{v.ratio:.2f} ({v.found:.0f} of {v.expected:.0f})")
    check("S1", "protein20 open circle", f"{step_factor('kak093').ratio:.2f}")


def part_b_strips():
    alphabets = part_b_alphabets()
    top, row_height, left, width = 1.25, 0.27, 2.0, 3.6
    sheet = Sheet("S1b", top + len(alphabets) * row_height + 0.45)
    sheet.title("Found over expected for the other alphabets, default calibration only")
    sheet.text(0.08, top - 0.05, "alphabet", va="bottom")
    sheet.text(1.72, top - 0.05, "$k$", va="bottom", ha="right")
    sheet.text(left + width + 0.12, top - 0.05, "$E$ ≤ 10", va="bottom")
    sheet.text(left + width + 0.72, top - 0.05, "$E$ ≤ 1", va="bottom")
    for row, (alphabet, k) in enumerate(alphabets):
        y = top + row * row_height
        middle = y + row_height / 2 - 0.02
        sheet.text(0.08, middle, f"{alphabet} {style.DAGGER}", va="center", font=style.MONO)
        sheet.text(1.72, middle, str(k), va="center", ha="right")
        ax = sheet.axes(left, y, width, row_height - 0.04)
        strip(sheet, ax)
        last = row == len(alphabets) - 1
        ax.tick_params(labelbottom=last)
        if last:
            ax.xaxis.set_major_formatter(lambda v, _: f"{v:g}")
            ax.set_xlabel(RATIO)
        values = [part_b(alphabet, "base", c) for c, _ in TRACKS]
        if not all(values):
            sheet.not_measured(ax, across=0.25)
            sheet.text(left + width + 0.12, middle, why_not(alphabet, "base"), va="center",
                       color=style.GREY)
            continue
        for (cutoff, height), value, x in zip(TRACKS, values, (0.12, 0.72)):
            sheet.mark(ax, "default", height, value, "x", f"{alphabet}, E ≤ {cutoff}",
                       edge_text=None)
            sheet.text(left + width + x, middle, value.text(), va="center")
    sheet.use("dagger")
    sheet.text(0.08, 0.86, "In each strip the upper mark is $E$ ≤ 10 and the lower mark is "
               "$E$ ≤ 1. Calibrations 2 to 10 were not measured for these alphabets.")
    sheet.key(0.3, 2)
    sheet.save()


if __name__ == "__main__":
    overview()
    part_b_strips()
