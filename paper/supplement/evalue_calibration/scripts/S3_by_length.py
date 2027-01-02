"""S3: found over expected by query length, and long proteins cut into pieces."""

from functools import partial

import style
from S2_by_cutoff import small_grid
from shared import (BASE, GROUPS, LENGTH, Sheet, Value, check, december, length_axis,
                    new_calibrations, part_b, read, series)

PIECES = "experiment-critic/cut_pieces_against_whole_proteins.csv"
PIECE_LABELS = ("whole,\n85–115", "whole,\nunder 150", "whole,\n150–299", "whole,\n300–499",
                "whole, 500+\n(uncut)", "100-residue\npieces", "200-residue\npieces",
                "300-residue\npieces")


def pieces():
    """{cutoff: eight values in file order}."""
    d = read(PIECES)
    out = {}
    for cutoff in (10, 1):
        rows = d[d.cutoff == cutoff]
        out[cutoff] = [Value(r.found_over_expected, r.found_pairs, r.expected_pairs, r.queries,
                             PIECES, r.poisson95_low, r.poisson95_high)
                       for r in rows.itertuples()]
        if len(rows) != len(PIECE_LABELS):
            raise LookupError(f"{PIECES}: {len(rows)} rows at cutoff {cutoff}")
    return out


def main():
    sheet = Sheet("S3", 9.0)
    sheet.title("Found over expected by query length, at $E$ ≤ 10".replace("$", ""))
    top, width = 1.7, 1.95
    for i, alphabet in enumerate(BASE):
        x = 0.5 + i * (width + 0.22)
        sheet.panel(x, top - 0.06, "abc"[i], alphabet, None if alphabet == "HP" else style.MONO)
        ax = sheet.axes(x, top, width, 1.75)
        sheet.ratio_axis(ax, title=i == 0)
        ax.tick_params(labelleft=i == 0)
        length_axis(ax)
        lines = series(alphabet)
        step = 0.72 / max(len(lines), 6)
        for j, (number, name, kind, value) in enumerate(lines):
            place = [n + (j - (len(lines) - 1) / 2) * step for n in range(4)]
            got = [value(10, g) for g in GROUPS]
            sheet.join(ax, [(p, v.ratio) for p, v in zip(place, got)], kind)
            for p, group, v in zip(place, GROUPS, got):
                sheet.mark(ax, kind, p, v, where=f"{alphabet}, {number}. {name}, {group}")

    top = 4.1
    sheet.panel(0.5, top - 0.06, "d", "HP: long shuffled proteins cut into pieces")
    ax = sheet.axes(0.5, top, 6.3, 1.4)
    sheet.ratio_axis(ax)
    got = pieces()
    for cutoff, shift in ((10, -0.13), (1, 0.13)):
        for n, (v, label) in enumerate(zip(got[cutoff], PIECE_LABELS)):
            sheet.mark(ax, "default", n + shift, v,
                       where=f"HP, {label.replace(chr(10), ' ')}, E ≤ {cutoff}")
            if n == 0:
                ax.annotate(f"$E$ ≤ {cutoff}", xy=(shift, v.range()[1]), xytext=(
                    shift + (-0.12 if cutoff == 10 else 0.12), 1.75), ha="center", va="bottom",
                    arrowprops=dict(arrowstyle="-", lw=style.JOIN, color=style.GREY,
                                    shrinkA=0, shrinkB=1))
    ax.set_xlim(-0.5, len(PIECE_LABELS) - 0.5)
    ax.set_xticks(range(len(PIECE_LABELS)), PIECE_LABELS)
    ax.set_xlabel("queries (lengths in residues)")

    top = 6.35
    sheet.panel(0.08, top - 0.27, "e", "the other alphabets, default calibration")
    small_grid(sheet, top + 0.02, lambda a: [(g, part_b(a, "base", 10, g)) for g in GROUPS],
               partial(length_axis, borders=True), small=True)
    sheet.text(3.7, 8.98, LENGTH, ha="center", va="bottom")
    sheet.text(0.08, 7.5, "found over expected (ratio)", rotation=90, va="center")
    sheet.key(0.3, 2, {m: f"{style.MARKS[m][1]} {style.DAGGER}"
                       for _, _, m in new_calibrations()})
    sheet.save()
    for what, stem in (("HP default", BASE["HP"]),
                       ("HP pair", "pairrule.hp_lehninger2.yeast_shuffled.sub8.ecoli")):
        check("S3", f"{what} by length",
              ", ".join(f"{december(stem, 10, g).ratio:.2f}" for g in GROUPS))
    for n, what in ((5, "100-residue pieces"), (4, "uncut")):
        check("S3", f"panel d {what}, E ≤ 10 and E ≤ 1",
              f"{got[10][n].ratio:.2f}, {got[1][n].ratio:.2f}")


if __name__ == "__main__":
    main()
