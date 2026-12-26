#!/usr/bin/env python3
"""Draw shuffled_fit_on_real_proteins from found_over_expected.csv."""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
import pandas as pd
import style
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, NullLocator

GROUPS = (("hp_lehninger2", "hp_thomas_dill2", "hp_kyte_doolittle2", "hp_thomas_dill_no_c2",
           "hp_lehninger_c_nonpolar2", "hp_pbotc_1st_ed2", "hp_lehninger_hpc3", "hp_pbotc_1st_ed_hpc3"),
          ("polarity4", "aro_hyd_chg_pol4", "gbmr4", "aro_hyd_arg_chg_pol5", "wwmj5", "dayhoff6",
           "gbmr7", "funcgroups8"), ("protein20",))
YEAST, ECOLI = ("real yeast", "E. coli"), ("real E. coli", "yeast")
TOP = [(YEAST, "unannotated", 10), (YEAST, "unannotated", 1),
       (ECOLI, "unannotated", 10), (ECOLI, "unannotated", 1)]
BOTTOM = [(("reversed yeast", "E. coli"), "all", 10), (("reversed E. coli", "yeast"), "all", 10),
          (YEAST, "unannotated_membrane", 10), (ECOLI, "unannotated_membrane", 10)]
LOW, HIGH = 0.1, 4
FITS = (("default", "default", -0.17), ("shuffled", "shuffled fit", 0.17))


def panel(ax, data, search, kind, cutoff):
    d = data[(data.queries == search[0]) & (data.database == search[1]) & (data.pairs_counted == kind)
             & (data.cutoff == cutoff) & (data.query_length_group == "pooled")]
    ax.axvspan(0.8, 1.25, **style.BAND[0], zorder=0)
    ax.axvline(1, **style.LINES["one"][0], zorder=1)
    ax.axvline(1.25, **style.LINES["limit"][0], zorder=1)
    y = 0
    ticks, names = [], []
    for group in GROUPS:
        for name in group:
            ax.axhline(y, color=style.PALE, lw=0.3, zorder=0)
            ticks.append(y)
            names.append(name)
            for fit, mark, shift in FITS:
                r = d[(d.alphabet == name) & (d.fit == fit)]
                if r.empty:
                    ax.text(0.115, y + shift, "not measured", color=style.GREY, va="center", fontsize=5)
                    continue
                r = r.iloc[0]
                look = style.MARKS[mark][0] | {"ms": 3.4}
                x = min(max(r.found_over_expected, LOW), HIGH)
                if x == r.found_over_expected:
                    ax.plot([max(r.low95, LOW), min(r.high95, HIGH)], [y + shift] * 2,
                            color=look["color"], lw=style.THIN, zorder=2)
                else:
                    ax.annotate("", (x * (1.22 if x == HIGH else 1 / 1.22), y + shift), (x, y + shift),
                                arrowprops=dict(arrowstyle="-|>", mutation_scale=4, lw=0.6,
                                                color=look["color"]), annotation_clip=False)
                if x == HIGH:
                    ax.text(x / 1.2, y + shift, f"{r.found_over_expected:.2g}", ha="right", va="center")
                ax.plot(x, y + shift, **look, clip_on=False, zorder=3)
            y += 1
        y += 0.6
    ax.set(xscale="log", xlim=(LOW, HIGH), ylim=(y - 1, -0.6))
    ax.xaxis.set_major_locator(FixedLocator((0.1, 0.25, 0.5, 1, 2, 4)))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels(("0.1", "0.25", "0.5", "1", "2", "4"))
    ax.set_yticks(ticks, names, font=style.MONO)
    ax.tick_params(axis="y", length=2)


def main():
    style.use()
    data = pd.read_csv(HERE / "found_over_expected.csv")
    fig = plt.figure(figsize=(style.WIDTH, 8.9))
    H = 8.9
    fig.text(0.012, 1 - 0.06 / H, "Do the E-values stay right on real proteins?", font=style.heading(10), va="top")
    dot = lambda m, words: Line2D([], [], **style.MARKS[m][0], label=words)
    fig.legend(handles=[dot("default", "default fit"), dot("shuffled fit", "fit on shuffled sequences"),
                        Line2D([], [], **style.LINES["range"][0], label="95% range"),
                        Patch(**style.BAND[0], label="0.8 to 1.25, in range"),
                        Line2D([], [], **style.LINES["one"][0], label="1, the right answer"),
                        Line2D([], [], **style.LINES["limit"][0], label="1.25; to its right, too many matches")],
               loc="upper left", bbox_to_anchor=(0.004, 1 - 0.27 / H), ncols=3, frameon=False,
               handletextpad=0.5, columnspacing=1.6, borderpad=0.2)
    left, wide, gap, tall = 1.62, 1.14, 0.22, 3.15
    for row, (panels, top, head) in enumerate((
            (TOP, 1.25, "Real proteins, pairs with no shared annotation (these decide)"),
            (BOTTOM, 5.38, "Two more checks, at E ≤ 10"))):
        fig.text(0.012, 1 - (top - 0.36) / H, "ab"[row], font=style.heading(), va="bottom")
        fig.text(0.035, 1 - (top - 0.36) / H, head, font=style.heading(), va="bottom")
        for i, (search, kind, cutoff) in enumerate(panels):
            ax = fig.add_axes([(left + i * (wide + gap)) / 7, 1 - (top + tall) / H, wide / 7, tall / H])
            panel(ax, data, search, kind, cutoff)
            source = search[0].replace("real ", "")
            title = (f"{source} queries,\n{search[1]} database, $E$ ≤ {cutoff}" if row == 0 else
                     f"{source} queries,\n{search[1]} database" if kind == "all" else
                     f"two membrane proteins,\n{source} on {search[1]}")
            ax.set_title(title, fontsize=style.SIZE, loc="left", pad=3)
            if i:
                ax.tick_params(labelleft=False)
        fig.text((left + 2 * wide + 1.5 * gap) / 7, 1 - (top + tall + 0.2) / H,
                 "pairs found over pairs expected (ratio)", ha="center", va="top")
    for ending, date in (("pdf", "CreationDate"), ("svg", "Date"), ("png", None)):
        fig.savefig(HERE / f"shuffled_fit_on_real_proteins.{ending}",
                    metadata={date: None} if date else None)


if __name__ == "__main__":
    main()
