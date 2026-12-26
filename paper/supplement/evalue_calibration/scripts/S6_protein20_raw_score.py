"""S6: protein20 pairs by whole raw score, against the closed form and the fitted line."""

import style
from shared import Sheet, Value, check, read

TABLE = "protein20/protein20_pairs_by_raw_score_with_lines.csv"
PANELS = (
    ("base.protein20.yeast_shuffled.ecoli", "shuffled yeast queries,\nE. coli database"),
    ("base.protein20.ecoli_shuffled.yeast", "shuffled E. coli queries,\nyeast database"),
    ("base.protein20.ecoli_shuffled.ecoli", "shuffled E. coli queries,\nE. coli database"),
)
FLOOR = 0.003


def main():
    d = read(TABLE)
    sheet = Sheet("S6", 3.72)
    sheet.title("protein20 pairs by whole raw score, against two computed lines")
    top, width = 1.12, 1.86
    for i, (stem, title) in enumerate(PANELS):
        rows = d[d.stem == stem].sort_values("raw_score_at_least")
        x = 0.78 + i * (width + 0.22)
        sheet.panel(x, top - 0.06, "abc"[i], title)
        ax = sheet.axes(x, top, width, 2.15)
        ax.set_yscale("log")
        ax.set_ylim(FLOOR, 1e7)
        ax.set_yticks([0.01, 1, 100, 10000, 1000000],
                      ["0.01", "1", "100", "10,000", "1,000,000"] if i == 0 else [""] * 5)
        ax.minorticks_off()
        ax.set_xlim(4.5, 12.5)
        ax.set_xticks(range(5, 13))
        ax.set_xlabel("raw score $S$ at least (score points)")
        ax.axvspan(4.5, 6.5, zorder=0, **style.DOTTED[0])
        s = rows.raw_score_at_least
        closed = rows.closed_form_pairs_in_source_table_computed
        ax.plot(s, closed, zorder=1, **style.LINES["closed line"][0])
        ax.plot(s, closed, zorder=2, **style.MARKS["formula"][0])
        ax.plot(s, rows.fitted_line_pairs_computed, zorder=1, **style.LINES["fitted line"][0])
        seen = rows[rows.pairs_found_measured > 0]
        ax.plot(seen.raw_score_at_least, seen.pairs_found_measured, zorder=3,
                **style.MARKS["default"][0])
        for r in rows.itertuples():
            where = f"{' '.join(title.split())}, S ≥ {r.raw_score_at_least}"
            for kind, value in (("default", r.pairs_found_measured),
                                ("closed line", r.closed_form_pairs_in_source_table_computed),
                                ("fitted line", r.fitted_line_pairs_computed)):
                sheet.rows.append((where, kind, Value(value, queries=r.n_queries,
                                                      source=f"{TABLE}, {stem}")))
        if i == 0:
            ax.set_ylabel("pairs (count)")
            for score in (7, 9):
                r = rows[s == score].iloc[0]
                check("S6", f"panel a, S ≥ {score}: found, closed form, fitted line",
                      f"{r.pairs_found_measured:,.0f}, "
                      f"{r.closed_form_pairs_in_source_table_computed:,.1f}, "
                      f"{r.fitted_line_pairs_computed:,.0f}")
                if score == 7:
                    check("S6", "found over closed form at S ≥ 7", f"{r.pairs_found_measured / r.closed_form_pairs_in_source_table_computed:.2f}")
    sheet.use("default", "formula", "fitted line", "dotted")
    sheet.key(0.3, 2, {"default": "measured: pairs found, default rule, default fit",
                       "formula": "computed: closed form (dashed line through open circles)",
                       "fitted line": "computed: line of the default fit",
                       "dotted": "the measured count is incomplete here"})
    sheet.save()


if __name__ == "__main__":
    main()
