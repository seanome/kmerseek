"""S5: fitted K and r_database across calibration draws, against the closed form."""

import math

import style
from matplotlib.ticker import FixedLocator, NullLocator
from shared import DECEMBER, OffsetFrom, Sheet, Value, check, one, part_b_alphabets, read, read_optional

DRAWS = "xC/calibrations.csv"
FITS = "fitted_constants_per_index.csv"
PART_B = "part_b_fitted_constants.csv"
ROWS = [("HP", "E. coli"), ("HP", "yeast"), ("gbmr4", "E. coli"), ("protein20", "E. coli"),
        ("protein20", "yeast")]
K_LOW, K_HIGH = 5e-5, 2
R_LOW, R_HIGH = 0.1, 1.1
BELOW = "below 0.00005"
SHIFT = {"default": 0.45, "shuffled fit": 0.6}  # height of a mark in its row, 0 to 1


def fits(setting, database):
    """[(kind, seed, K text, r_database)] of the refits that were done."""
    d = read(DRAWS, dtype={"K": str})
    d = d[(d.setting == setting) & (d.database == database) & (d.state == "done")]
    out = []
    for r in d.itertuples():
        name = r.name.strip("`")
        kind = "shuffled fit" if name.startswith("shufnull") else "default"
        out.append((kind, name[-1], r.K, float(r.r_database)))
    return out


def closed_form(frame, alphabet, database):
    d = frame[(frame.alphabet == alphabet) & (frame.database == database)
              & (frame.index_name == "default")]
    return float(one(d, (alphabet, database)).closed_form_K_computed)


def seeds(ax, points, y, log, avoid=None):
    """Seed numbers beside their marks, pushed apart and off the axis line and `avoid`."""
    def place(v):
        lo, hi = ax.get_xlim()
        return ((math.log(v / lo) / math.log(hi / lo)) if log else (v - lo) / (hi - lo))
    for kind in ("default", "shuffled fit"):
        row = sorted((place(v), v, s) for k, s, v in points if k == kind)
        if not row:
            continue
        up = -1 if kind == "default" else 1
        spots = [p for p, _, _ in row]
        for _ in range(60):
            for a in range(len(spots) - 1):
                gap = spots[a + 1] - spots[a]
                if gap < 0.042:
                    spots[a] -= (0.043 - gap) / 2
                    spots[a + 1] += (0.043 - gap) / 2
        spots = [max(s, 0.025) for s in spots]
        if avoid:
            line = place(avoid)
            spots = [line + 0.03 if abs(s - line) < 0.03 else s for s in spots]
        for spot, (_, v, seed) in zip(spots, row):
            lo, hi = ax.get_xlim()
            x = lo * (hi / lo) ** spot if log else lo + spot * (hi - lo)
            at = y + SHIFT[kind]
            ax.annotate(seed, xy=(v, at), xytext=(x, at + up * (0.25 if up < 0 else 0.13)), ha="center",
                        va="bottom" if up < 0 else "top", annotation_clip=False,
                        color=style.TEAL if kind == "shuffled fit" else style.BLACK,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color=style.GREY, shrinkA=0,
                                        shrinkB=2.5))


def main():
    part_b, others = read_optional(PART_B), part_b_alphabets()
    rows_a, tall, short = len(ROWS), 0.4, 0.2
    height = rows_a * tall + len(others) * short
    top = 1.2
    sheet = Sheet("S5", top + height + 0.5)
    sheet.title("Fitted constants across calibration draws, against the closed form")
    left = sheet.axes(1.75, top, 2.75, height)
    right = sheet.axes(4.75, top, 2.15, height)
    sheet.panel(1.75, top - 0.06, "a", "$K$", {"size": style.PANEL_SIZE})
    sheet.panel(4.75, top - 0.06, "b", r"$r_{\mathrm{database}}$", {"size": style.PANEL_SIZE})
    scale = short / tall
    for ax in (left, right):
        ax.set_ylim(rows_a + len(others) * scale, 0)
        ax.set_yticks([])
        for y in range(1, rows_a):
            ax.axhline(y, color=style.PALE, lw=style.AXIS_LINE, zorder=0.2)
        ax.axhline(rows_a, color=style.BLACK, lw=style.THIN, zorder=0.2)
    left.set_xscale("log")
    left.set_xlim(K_LOW, K_HIGH)
    left.xaxis.set_major_locator(FixedLocator([1e-4, 1e-3, 1e-2, 0.1, 1]))
    left.xaxis.set_minor_locator(NullLocator())
    left.xaxis.set_major_formatter(lambda v, _: f"{v:g}")
    left.set_xlabel("$K$ (no unit)")
    right.set_xlim(R_LOW, R_HIGH)
    right.set_xlabel(r"$r_{\mathrm{database}}$ (no unit)")
    right.axvline(1, zorder=0.5, **style.LINES["closed line"][0])
    sheet.use("closed line")

    december = read(FITS)
    codes = {v: k for k, v in DECEMBER.items()}

    def draw(kind, y, k_text, slope, where, source):
        look = style.MARKS[kind][0]
        sheet.use(kind)
        below = k_text == BELOW or float(k_text) < K_LOW
        k = K_LOW if below else float(k_text)
        if not (k <= K_HIGH and R_LOW <= slope <= R_HIGH):
            raise ValueError(f"{where}: K {k}, r_database {slope} is off the axis")
        left.plot([k], [y], zorder=3, clip_on=False, **look)
        right.plot([slope], [y], zorder=3, clip_on=False, **look)
        if below:
            left.annotate("", xy=(-9, 0), xycoords=OffsetFrom(left, k, y),
                          xytext=(k, y), textcoords="data", annotation_clip=False,
                          arrowprops=dict(arrowstyle="-|>", mutation_scale=4, shrinkA=2,
                                          shrinkB=0, lw=style.THIN, color=look["color"]))
        sheet.rows.append((f"{where}, K", kind, Value(k, source=f"{source} ({k_text})")))
        sheet.rows.append((f"{where}, r_database", kind, Value(slope, source=source)))
        return k

    for y, (setting, database) in enumerate(ROWS):
        label = sheet.text(0.08, top + (y + 0.5) * tall, setting, va="center",
                           **({} if setting == "HP" else {"font": style.MONO}))
        label.set_in_layout(True)
        sheet.text(0.72, top + (y + 0.5) * tall, f"on {database}", va="center")
        ks, slopes = [], []
        for kind, seed, k_text, slope in fits(setting, database):
            where = f"{setting} on {database}, {'shuffled ' if kind != 'default' else ''}seed {seed}"
            k = draw(kind, y + SHIFT[kind], k_text, slope, where, DRAWS)
            ks.append((kind, seed, k))
            slopes.append((kind, seed, slope))
            if k_text == BELOW:
                left.annotate(BELOW, xy=(k, y + SHIFT["default"]), xytext=(3, -7), va="top",
                              textcoords="offset points", annotation_clip=False)
        seeds(left, ks, y, True)
        seeds(right, slopes, y, False, avoid=1)
        closed = closed_form(december, codes[setting], database)
        left.plot([closed], [y + SHIFT["default"]], zorder=3, **style.MARKS["formula"][0])
        sheet.use("formula")
        sheet.rows.append((f"{setting} on {database}, closed-form K", "formula",
                           Value(closed, source=FITS)))
    for i, (alphabet, _) in enumerate(others):
        y = rows_a + (i + 0.5) * scale
        sheet.text(0.08, top + rows_a * tall + (i + 0.5) * short, f"{alphabet} {style.DAGGER}",
                   va="center", font=style.MONO)
        sheet.use("dagger")
        d = part_b if part_b.empty else part_b[
            (part_b.alphabet == alphabet) & (part_b.database == "E. coli")
            & (part_b.index_name == "default")]
        if len(d) == 0 or math.isnan(d.iloc[0].r_database):
            for ax in (left, right):
                ax.text(0.5, y, style.NOT_MEASURED, transform=ax.get_yaxis_transform(),
                        ha="center", va="center", color=style.GREY)
            sheet.use("not measured")
            continue
        r = d.iloc[0]
        draw("default", y, f"{r.K}", float(r.r_database), alphabet, PART_B)
        if not math.isnan(r.closed_form_K_computed):
            left.plot([r.closed_form_K_computed], [y], zorder=2.9, **style.MARKS["formula"][0])
            sheet.rows.append((f"{alphabet}, closed-form K", "formula",
                               Value(r.closed_form_K_computed, source=PART_B)))
    sheet.text(0.08, 0.78, "Numbers beside marks are calibration draws (seeds). Below the line: "
               "seed 1 only, on E. coli.")
    sheet.key(0.3, 2, {"default": "measured: default fit",
                       "shuffled fit": "measured: fit on shuffled sequences",
                       "formula": "computed: closed-form $K$",
                       "closed line": "computed: closed form, $r_{\\mathrm{database}}$ = 1"})
    sheet.save()
    for setting, database in (("HP", "E. coli"), ("protein20", "E. coli")):
        check("S5", f"{setting} on {database}, seed: K, r_database", "; ".join(
            f"{s}: {k}, {r:.3f}" for kind, s, k, r in fits(setting, database)
            if kind == "default"))
        check("S5", f"{setting} on {database}, closed-form K",
              f"{closed_form(december, codes[setting], database):.4f}")


if __name__ == "__main__":
    main()
