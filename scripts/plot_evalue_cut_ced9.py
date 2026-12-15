#!/usr/bin/env python3
"""Each target's lowest region E-value for CED-9 against the 25-protein BCL-2 test fixture,
hp_lehninger2 k=12, against the default --max-evalue 10.

The TSV is from the two searches of test_cli_search_writes_no_inf (src/rust/tests/test_cli.rs)
with every pair written (--max-evalue inf): "exact" (no extension) and "extended"
(--extend-mismatch-penalty 2 --ka-k 0.03). Proteins with a Pfam Bcl-2 domain (PF00452,
scripts/testdata/bcl2_25_pfam_domains.tsv) are CED-9's family.

    python scripts/plot_evalue_cut_ced9.py
"""

import csv
import os

import pubfig as pf

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "docs", "images", "evalue_cut_ced9_bcl2_25_hp_k12.tsv")
PFAM = os.path.join(HERE, "testdata", "bcl2_25_pfam_domains.tsv")
OUT = os.path.join(HERE, "..", "docs", "images", "evalue_cut_ced9_bcl2_25_hp_k12")
CUTOFF = 10
FAMILY, OTHER = pf.OKABE_ITO["vermillion"], pf.GREY


def read():
    with open(PFAM) as f:
        bcl2 = {r["accession"] for r in csv.DictReader(f, delimiter="\t") if r["pfam_id"] == "PF00452"}
    rows = {}
    with open(DATA) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.setdefault(r["gene"], {"family": r["accession"] in bcl2})[r["search"]] = float(
                r["lowest_region_evalue"])
    return rows


def main():
    pf.use_style()
    rows = read()
    genes = sorted(rows, key=lambda g: rows[g]["exact"], reverse=True)
    fig, ax = pf.figure(pf.ONE_COLUMN_MM, 105)
    for y, gene in enumerate(genes):
        colour = FAMILY if rows[gene]["family"] else OTHER
        ax.axhline(y, color="#e5e5e5", lw=0.3, zorder=0)
        ax.plot(rows[gene]["exact"], y, "o", color=colour, ms=4)
        ax.plot(rows[gene]["extended"], y, "o", mfc="white", mec=colour, ms=4, mew=0.8)
    ax.axvline(CUTOFF, color="black", ls="--", lw=0.6)
    ax.set_xscale("log")
    ticks = [0.1, 1, 10, 100]
    ax.set_xticks(ticks, [f"{t:g}" for t in ticks])
    ax.minorticks_off()
    ax.set_yticks(range(len(genes)), genes)
    ax.set_xlabel("lowest region E-value of the pair")
    ax.set_ylim(-0.7, len(genes) - 0.3)
    handles = [
        ax.plot([], [], "o", color=FAMILY, ms=4, label="Bcl-2 domain (CED-9's family)")[0],
        ax.plot([], [], "o", color=OTHER, ms=4, label="no Bcl-2 domain")[0],
        ax.plot([], [], "o", color="black", ms=4, label="exact runs")[0],
        ax.plot([], [], "o", mfc="white", mec="black", ms=4, label="extended (penalty 2)")[0],
        ax.plot([], [], color="black", ls="--", lw=0.6, label="--max-evalue 10: left of it is kept")[0],
    ]
    fig.legend(handles=handles, loc="outside upper center", ncol=2, frameon=False)
    pf.save(fig, OUT, formats=("png", "svg"))


if __name__ == "__main__":
    main()
