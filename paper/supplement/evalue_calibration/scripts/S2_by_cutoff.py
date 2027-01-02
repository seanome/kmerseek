"""S2: found over expected against the E-value cutoff."""

import style
from S1_overview import STEP_RUN
from shared import (BASE, CUTOFFS, LOW, Sheet, check, cutoff_axis, december, draws, new_calibrations,
                    part_b, part_b_alphabets, series, step_factor, why_not)

SMALL_LABELS = (0.1, 0.25, 0.5, 1, 2, 4)


def two_lines(name):
    """A long alphabet name broken after the underscore nearest its middle."""
    if len(name) < 15:
        return name
    breaks = [i + 1 for i, c in enumerate(name) if c == "_"]
    at = min(breaks, key=lambda i: abs(i - len(name) / 2))
    return f"{name[:at]}\n{name[at:]}"


def small_grid(sheet, top, values, axis, run="base", small=False):
    """Seven small panels to a row, one for each part B alphabet; values(alphabet) is a list."""
    left, wide, high = 0.5, 0.925, 0.86 if small else 1.02
    alphabets = part_b_alphabets()
    bottom, low_in_last_row = [], False
    for i, (alphabet, _) in enumerate(alphabets):
        row, column = divmod(i, 7)
        x, y = left + column * wide, top + row * high
        sheet.text(x, y - 0.03, f"{two_lines(alphabet)} {style.DAGGER}", va="bottom", font=style.MONO)
        ax = sheet.axes(x, y, wide - 0.13, high - 0.42)
        sheet.ratio_axis(ax, "y", (0.1, 0.25, 1, 4) if small else SMALL_LABELS, title=False)
        axis(ax, title=False)
        ax.tick_params(labelleft=column == 0)
        last = i + 7 >= len(alphabets)
        ax.tick_params(labelbottom=last)
        if last:
            bottom.append(ax)
        got = values(alphabet)
        if not all(v for _, v in got):
            sheet.not_measured(ax, why_not(alphabet, run), 0.3)
            continue
        sheet.join(ax, [(n, v.ratio) for n, (_, v) in enumerate(got)], "default")
        if last and any(v.ratio < LOW for _, v in got):
            low_in_last_row = True
        for n, (where, value) in enumerate(got):
            sheet.mark(ax, "default", n, value, where=f"{alphabet}, {where}", edge_text="inside")
    if low_in_last_row:  # room for the arrows below the axis
        for ax in bottom:
            ax.tick_params(axis="x", pad=9)
    sheet.use("dagger")


def main():
    sheet = Sheet("S2", 8.7)
    sheet.title("Found over expected against the E-value cutoff")
    top, width = 1.85, 1.95
    for i, alphabet in enumerate(BASE):
        x = 0.5 + i * (width + 0.22)
        sheet.panel(x, top - 0.06, "abc"[i], alphabet, None if alphabet == "HP" else style.MONO)
        ax = sheet.axes(x, top, width, 2.1)
        sheet.ratio_axis(ax, title=i == 0)
        ax.tick_params(labelleft=i == 0)
        cutoff_axis(ax)
        lines = series(alphabet)
        step = 0.72 / max(len(lines), 6)
        for j, (number, name, kind, value) in enumerate(lines):
            place = [n + (j - (len(lines) - 1) / 2) * step for n in range(4)]
            got = [value(c) for c in CUTOFFS]
            sheet.join(ax, [(p, v.ratio) for p, v in zip(place, got)], kind)
            for p, cutoff, v in zip(place, CUTOFFS, got):
                sheet.mark(ax, kind, p, v, where=f"{alphabet}, {number}. {name}, E ≤ {cutoff}")
            if alphabet == "protein20" and kind == "closed":
                right = step_factor(STEP_RUN[kind])
                sheet.join(ax, [(p, right.ratio) for p in place], "formula", dashed=True)
                for p in place:
                    sheet.mark(ax, "formula", p, right, where=f"{alphabet}, {number}. {name}",
                               show_range=False)
            if kind == "default":
                for p, cutoff in list(zip(place, CUTOFFS))[1:]:
                    for seed, v in draws(alphabet, cutoff):
                        sheet.mark(ax, "draw", p - 0.2, v, show_range=False,
                                   where=f"{alphabet}, 7. draw {seed}, E ≤ {cutoff}")
    sheet.edge_numbers(pad=44, rotation=90)
    y = 5.4
    sheet.panel(0.08, y - 0.32, "d", "the other alphabets, default calibration")
    small_grid(sheet, y + 0.08, lambda a: [(f"E ≤ {c}", part_b(a, "base", c)) for c in CUTOFFS],
               cutoff_axis)
    sheet.text(3.7, 8.47, "E-value cutoff (expected chance regions)", ha="center")
    sheet.text(0.08, 6.95, "found over expected (ratio)", rotation=90, va="center")
    sheet.key(0.3, 2, {m: f"{style.MARKS[m][1]} {style.DAGGER}"
                       for _, _, m in new_calibrations()})
    sheet.save()
    for what, stem in (("gbmr4 default", BASE["gbmr4"]),
                       ("gbmr4 pair", "pairrule.gbmr4.yeast_shuffled.sub32.ecoli"),
                       ("HP default", BASE["HP"])):
        got = [december(stem, c) for c in CUTOFFS]
        check("S2", f"{what} at 100, 10, 1, 0.1", ", ".join(f"{v.ratio:.2f}" for v in got)
              + f" (last from {got[-1].found:.0f} pairs)")


if __name__ == "__main__":
    main()
