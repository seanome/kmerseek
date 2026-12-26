"""S4: kinds of query under the three rules for the chance match rate."""

import numpy as np
import style
from shared import TICKS, Sheet, Value, check, code, december, one, read

LABELS = "homolog-labels/{}.hp_lehninger2.yeast.sub8.ecoli.by_cutoff.tsv"
MEMBRANE = "p3b/membrane_pairs_real_and_reversed.tsv"
RULES = ("default", "pair", "scaled")
RULE_WORDS = {"default": "default rule", "pair": "rule pair", "scaled": "rule region-scaled"}


def searches(*stems):
    """Values of three searches, None where the rule was not measured."""
    return lambda cutoff: [december(s, cutoff) if s else None for s in stems]


def unannotated(cutoff):
    out = []
    for run in ("real", "realpair", "realscaled"):
        name = LABELS.format(run)
        d = read(name)
        r = one(d[np.isclose(d.evalue_cutoff, cutoff)], name)
        out.append(Value(r.found_over_expected_not_loose, r.found_not_loose,
                         r.expected_not_loose, r.n_queries, name))
    return out


def membrane(which):
    def values(cutoff):
        d = read(MEMBRANE)
        out = []
        for rule in RULES:
            r = one(d[(d.queries == "real, no shared annotation")
                      & (d.rule == RULE_WORDS[rule])
                      & np.isclose(d.evalue_cutoff, cutoff)], rule)
            limits = ((r.both_membrane_low95, r.both_membrane_high95)
                      if which == "both_membrane" else ())
            out.append(Value(r[f"{which}_found_over_expected"], r[f"{which}_found"],
                             r[f"{which}_expected"], 759, MEMBRANE, *limits))
        return out
    return values


HP = [
    ("shuffled yeast", searches(*(f"{r}.hp_lehninger2.yeast_shuffled.sub8.ecoli"
                                  for r in ("base", "pairrule", "regionscaled")))),
    ("random, yeast composition,\nreal database", searches(
        "iidreal.hp_lehninger2.yeast_iidq.sub8.ecoli",
        "iidrealpair.hp_lehninger2.yeast_iidq.sub8.ecoli", None)),
    ("reversed real yeast", searches(*(f"{r}.hp_lehninger2.yeast_reversed.sub8.ecoli"
                                       for r in ("reversed", "pairrule", "regionscaled")))),
    ("real yeast, pairs with\nno shared annotation", unannotated),
    ("of those: pairs of two\nmembrane proteins", membrane("both_membrane")),
    ("of those: all other pairs", membrane("other")),
]
GBMR4 = [
    ("shuffled yeast", searches("base.gbmr4.yeast_shuffled.sub16.ecoli",
                                "pairrule.gbmr4.yeast_shuffled.sub32.ecoli",
                                "regionscaled.gbmr4.yeast_shuffled.sub32.ecoli")),
    (HP[1][0], None),
    ("reversed real yeast", searches(*(f"{r}.gbmr4.yeast_reversed.sub32.ecoli"
                                       for r in ("reversed", "pairrule", "regionscaled")))),
    *((label, None) for label, _ in HP[3:]),
]
ROW = 0.52


def panel(sheet, x, width, top, letter, title, rows, labels):
    sheet.panel(x, top - 0.06, letter, title, None if title == "HP" else style.MONO)
    ax = sheet.axes(x, top, width, ROW * len(rows))
    sheet.ratio_axis(ax, "x", TICKS if labels else (0.1, 0.25, 0.5, 1, 2, 4))
    ax.set_ylim(len(rows), 0)
    ax.set_yticks([])
    for i, (label, values) in enumerate(rows):
        if i:
            ax.axhline(i, color=style.PALE, lw=style.AXIS_LINE, zorder=0.2)
        if labels:
            ax.text(-0.17, i + 0.5, label, transform=ax.get_yaxis_transform(), ha="right",
                    va="center", multialignment="right")
        if values is None:
            ax.text(0.28, i + 0.5, style.NOT_MEASURED, transform=ax.get_yaxis_transform(),
                    ha="center", va="center", color=style.GREY)
            sheet.use("not measured")
            continue
        for cutoff, first in ((10, 0.14), (1, 0.62)):
            if labels and i == 0:
                ax.text(-0.02, first + 0.12, f"$E$ ≤ {cutoff}", ha="right", va="center",
                        transform=ax.get_yaxis_transform())
            for j, (rule, value) in enumerate(zip(RULES, values(cutoff))):
                y = i + first + j * 0.125
                if value is None:
                    if cutoff == 10:
                        ax.text(1.02, i + 0.5, code("the rule\n`region-`\n`scaled`:\nnot measured"),
                                transform=ax.get_yaxis_transform(), va="center",
                                color=style.GREY)
                        sheet.use("not measured")
                    continue
                words = " ".join(label.split())
                sheet.mark(ax, rule, y, value, "x", f"{title}, {words}, E ≤ {cutoff}")
    return ax


def main():
    top = 1.3
    sheet = Sheet("S4", top + ROW * len(HP) + 0.45)
    sheet.title("Kinds of query under the three rules for the chance match rate")
    panel(sheet, 2.05, 2.3, top, "a", "HP", HP, True)
    panel(sheet, 5.1, 1.8, top, "b", "gbmr4", GBMR4, False)
    sheet.key(0.3, 2)
    sheet.save()
    for name, i in (("reversed real yeast", 2), ("no shared annotation", 3),
                    ("two membrane proteins", 4), ("all other pairs", 5)):
        for cutoff in (10, 1):
            got = HP[i][1](cutoff)
            check("S4", f"HP {name}, E ≤ {cutoff}: default, pair, region-scaled",
                  ", ".join(f"{v.ratio:.2f}" for v in got)
                  + f" (pair: {got[1].found:.0f} of {got[1].expected:.0f})")
    check("S4", "gbmr4 reversed, pair, E ≤ 10", f"{GBMR4[2][1](10)[1].ratio:.2f}")


if __name__ == "__main__":
    main()
