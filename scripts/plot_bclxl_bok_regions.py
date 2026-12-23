#!/usr/bin/env python3
"""Draw BCL-xL against BOK: where each matched region sits on the two proteins, which two
regions the chaining step tries to join, and both of those regions residue by residue.

A matched region lines two stretches up residue for residue, with no gaps (BLAST calls
this a high-scoring segment pair). The input CSV is the search in
`test_cli_chaining_never_drops_a_pair` without chaining, with every pair written:

    kmerseek index --input tests/testdata/fasta/bcl2_first25_*.fasta.gz --output idx \\
        --ksize 12 --alphabet hp --ka-queries 0
    kmerseek search --query tests/testdata/fasta/bcl2_first25_*.fasta.gz --target idx \\
        --output plain.csv --ksize 12 --alphabet hp --max-evalue inf \\
        --extend-mismatch-penalty 2 --ka-k 0.03 --pr-same-from pair
    python scripts/plot_bclxl_bok_regions.py --csv plain.csv \\
        --fasta tests/testdata/fasta/bcl2_first25_*.fasta.gz \\
        --output docs/images/bclxl_bok_matched_regions_hp_k12

The chain's E-value is computed with the formula of `chain_regions` in src/rust/search.rs.
"""

import argparse
import math

import matplotlib
import polars as pl
import screed

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle

import pubfig as pf

QUERY, TARGET = "B2CL1_HUMAN", "BOK_HUMAN"
# BH motifs, 1-based and inclusive, from UniProt Q07817 (BCL-xL) and Q9UMX3 (BOK),
# "Motif" features, read 2026-12-22.
MOTIFS = {
    QUERY: {"BH4": (4, 24), "BH3": (86, 100), "BH1": (129, 148), "BH2": (180, 195)},
    TARGET: {"BH4": (32, 44), "BH3": (66, 82), "BH1": (112, 131), "BH2": (164, 178)},
}
MOTIF_COLOUR = {
    "BH1": pf.OKABE_ITO["blue"],
    "BH2": pf.OKABE_ITO["vermillion"],
    "BH3": pf.OKABE_ITO["bluish_green"],
    "BH4": pf.OKABE_ITO["reddish_purple"],
}
CHAIN_MEMBER = pf.OKABE_ITO["orange"]  # the two regions the chaining step tries to join
OTHER_REGION = pf.GREY  # every other matched region of the pair
SHARED_WORD = pf.OKABE_ITO["sky_blue"]  # inside a 12-letter HP word both proteins share
# Text on each motif bar: white only where it has 4.5:1 contrast (blue); black elsewhere.
MOTIF_TEXT = {"BH1": "white", "BH2": "black", "BH3": "black", "BH4": "black"}
HYDROPHOBIC_FILL = pf.OKABE_ITO["yellow"]  # the box behind an h; grey means other regions
HYDROPHOBIC = set("AFGILMPVWY")  # hp (Lehninger) alphabet: the rest are polar
K = 12
CHAIN_MAX_GAP, CHAIN_MAX_SHIFT = 100, 50  # the test's chaining settings
# Sizes, set once. Row labels and panel text 6 pt (the style's tick and legend size), labels on
# the drawing 5 pt, amino acids 5.5 pt so that 50 fit one row, panel letters 8 pt bold.
TEXT_PT, SMALL_PT, RESIDUE_PT, LETTER_PT = 6, 5, 5.5, 8
# Line widths: the chain bracket 0.75 pt, a same-HP-letter tick 0.6 pt, box outlines 0.3 pt.
# The protein backbone uses the style's 1 pt data line.
BRACKET_LW, TICK_LW, OUTLINE_LW = 0.75, 0.6, 0.3


def read_fasta(path):
    """Return {UniProt entry name: sequence}, read with screed (gzip or plain)."""
    with screed.open(path) as records:
        return {rec.name.split()[0].split("|")[-1]: rec.sequence for rec in records}


def hp(seq):
    return "".join("h" if c in HYDROPHOBIC else "p" for c in seq)


def pair_regions(csv, query, target):
    """The pair's matched regions as dicts, 0-based half-open, in query order."""
    # Every row is read before column types are set, as scan_csv does in visualize_hits.
    df = pl.read_csv(csv, infer_schema_length=None).filter(
        pl.col("query_name").str.contains(query) & pl.col("target_name").str.contains(target)
    )
    cols = ["region_start", "region_end", "target_start", "target_end", "region_ka_evalue"]
    return df.select(cols).sort("region_start", "target_start").to_dicts()


def normalised(region, n_residues, target_len):
    """lambda S - ln(K m n_t) of one region, from its E-value K m N e^(-lambda S)."""
    return math.log(n_residues / (target_len * region["region_ka_evalue"]))


def sum_ln_p(t, r):
    """karlin_altschul_sum_ln_p in src/rust/search.rs: ln of the chance that r region scores,
    each less the size of the search, add up to at least t nats (t and r as in
    docs/evalue.md, "Chaining")."""
    if t <= 0:
        return 0.0
    return min(-t + (r - 1) * math.log(t) - math.lgamma(r + 1) - math.lgamma(r), 0.0)


def first_chain(regions, n_residues, target_len):
    """The first chain of two or more regions that the greedy rule in chain_regions opens. A
    region with no Karlin-Altschul E-value (its own lambda is 0) never joins, as in Rust."""
    diag = lambda region: region["target_start"] - region["region_start"]
    chain = []
    for region in regions:
        if region["region_ka_evalue"] is None or normalised(region, n_residues, target_len) <= 0:
            if len(chain) > 1:
                return chain
            chain = []
            continue
        if chain:
            last = chain[-1]
            colinear = region["region_start"] >= last["region_end"] and (
                region["target_start"] >= last["target_end"]
            )
            gap_ok = colinear and region["region_start"] - last["region_end"] <= CHAIN_MAX_GAP
            shift_ok = abs(diag(chain[0]) - diag(region)) <= CHAIN_MAX_SHIFT
            if not (gap_ok and shift_ok):
                if len(chain) > 1:
                    return chain
                chain = []
        chain.append(region)
    return chain if len(chain) > 1 else []


def draw_protein(ax, y, length, motifs, label, above):
    ax.plot([0.5, length + 0.5], [y, y], color="black", solid_capstyle="butt")
    for name, (a, b) in motifs.items():
        ax.add_patch(
            Rectangle((a - 0.5, y - 0.06), b - a + 1, 0.12, color=MOTIF_COLOUR[name], lw=0)
        )
        ty = y + 0.1 if above else y - 0.1
        ax.text(
            (a + b) / 2,
            ty,
            f"{name}\n{a}-{b}" if above else f"{a}-{b}\n{name}",
            ha="center",
            va="bottom" if above else "top",
            fontsize=SMALL_PT,
            linespacing=1.1,
        )
    ax.text(-4, y, f"{label}\n{length} aa", ha="right", va="center", fontsize=TEXT_PT)


def draw_overview(ax, seqs, regions, chain, chain_e):
    lq, lt = len(seqs[QUERY]), len(seqs[TARGET])
    yq, yt = 1.0, 0.0
    for region in regions:
        member = any(region is c for c in chain)
        # Grey on top, outlined, so a grey region inside an orange one stays visible.
        colour, alpha = (CHAIN_MEMBER, 0.6) if member else (OTHER_REGION, 0.35)
        qs, qe = region["region_start"] + 0.5, region["region_end"] + 0.5
        ts, te = region["target_start"] + 0.5, region["target_end"] + 0.5
        ax.add_patch(
            Polygon(
                [(qs, yq - 0.07), (qe, yq - 0.07), (te, yt + 0.07), (ts, yt + 0.07)],
                closed=True,
                facecolor=colour,
                alpha=alpha,
                edgecolor="none" if member else "#606060",
                lw=OUTLINE_LW,
                zorder=1 if member else 2,
            )
        )
    draw_protein(ax, yq, lq, MOTIFS[QUERY], "BCL-xL", above=True)
    draw_protein(ax, yt, lt, MOTIFS[TARGET], "BOK", above=False)
    # Each region's label sits under BOK, below the band's end on BOK, where no motif label
    # is: the weak region's under its right half, clear of BOK's BH3 label, and the strong
    # region's under its last residues.
    weak, strong = sorted(chain, key=lambda region: -region["region_ka_evalue"])
    for region, x in (
        (weak, (weak["target_start"] + weak["target_end"]) / 2 + 3),
        (strong, strong["target_end"] - 10),
    ):
        e = region["region_ka_evalue"]
        etxt = f"{e:.2g}" if e < 0.01 else f"{e:.0f}"
        span = (
            f"BCL-xL {region['region_start'] + 1}-{region['region_end']}\n"
            f"BOK {region['target_start'] + 1}-{region['target_end']}"
        )
        ax.text(
            x,
            yt - 0.1,
            f"E = {etxt}\n{span}",
            ha="center",
            va="top",
            fontsize=SMALL_PT,
            linespacing=1.1,
        )
    # The chain the chaining step would make: from the first member's start to the last's end.
    a, b = chain[0]["region_start"] + 0.5, chain[-1]["region_end"] + 0.5
    yb = 1.55
    ax.plot([a, a, b, b], [yb - 0.06, yb, yb, yb - 0.06], color="black", lw=BRACKET_LW)
    ax.text(
        (a + b) / 2,
        yb + 0.04,
        f"Joined as one chain, BCL-xL {chain[0]['region_start'] + 1}-{chain[-1]['region_end']} "
        f"would have E = {chain_e:.2g},\nhigher than {strong['region_ka_evalue']:.2g} for the "
        "strong region alone, so the chain is not made and the two stay separate rows",
        ha="center",
        va="bottom",
        fontsize=SMALL_PT,
    )
    ax.set_xlim(-30, max(lq, lt) + 3)
    ax.set_ylim(-0.55, 1.95)
    ax.spines["bottom"].set_bounds(0, max(lq, lt))
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Residue (aa)")


def identical_residues(seqs, region):
    """How many aligned residue pairs of `region` are the same amino acid."""
    query_aa = seqs[QUERY][region["region_start"] : region["region_end"]]
    target_aa = seqs[TARGET][region["target_start"] : region["target_end"]]
    return sum(a == b for a, b in zip(query_aa, target_aa))


def motif_of(name, pos1):
    for m, (a, b) in MOTIFS[name].items():
        if a <= pos1 <= b:
            return m
    return None


def draw_residues(ax, seqs, region, start, stop):
    """Residues start..stop-1 of `region` (offsets into it), one column each."""
    qs, ts = region["region_start"], region["target_start"]
    query_aa = seqs[QUERY][qs + start : qs + stop]
    target_aa = seqs[TARGET][ts + start : ts + stop]
    qh_all = hp(seqs[QUERY][region["region_start"] : region["region_end"]])
    th_all = hp(seqs[TARGET][region["target_start"] : region["target_end"]])
    shared = [False] * len(qh_all)
    for i in range(len(qh_all) - K + 1):
        if qh_all[i : i + K] == th_all[i : i + K]:
            shared[i : i + K] = [True] * K
    rows = {"qmotif": 6, "qaa": 5, "qhp": 4, "tick": 3, "thp": 2, "taa": 1, "tmotif": 0}
    for j in range(stop - start):
        i = start + j
        x = j
        if shared[i]:
            ax.add_patch(
                Rectangle(
                    (x - 0.5, rows["tick"] - 0.45), 1, 0.9, color=SHARED_WORD, alpha=0.45, lw=0
                )
            )
        for aa, h, yaa, yhp in (
            (query_aa[j], qh_all[i], rows["qaa"], rows["qhp"]),
            (target_aa[j], th_all[i], rows["taa"], rows["thp"]),
        ):
            ax.text(x, yaa, aa, ha="center", va="center", family="monospace", fontsize=RESIDUE_PT)
            fill = HYDROPHOBIC_FILL if h == "h" else "white"
            ax.add_patch(
                Rectangle(
                    (x - 0.45, yhp - 0.4),
                    0.9,
                    0.8,
                    facecolor=fill,
                    edgecolor="#707070",
                    lw=OUTLINE_LW,
                )
            )
            ax.text(x, yhp, h, ha="center", va="center", family="monospace", fontsize=SMALL_PT)
        if qh_all[i] == th_all[i]:
            ax.plot([x, x], [rows["tick"] - 0.35, rows["tick"] + 0.35], color="black", lw=TICK_LW)
        for name, pos0, y in ((QUERY, qs + i, rows["qmotif"]), (TARGET, ts + i, rows["tmotif"])):
            m = motif_of(name, pos0 + 1)
            if m:
                ax.add_patch(Rectangle((x - 0.5, y - 0.25), 1, 0.5, color=MOTIF_COLOUR[m], lw=0))
    # motif names, once per run of motif columns
    for name, base, y in ((QUERY, qs, rows["qmotif"]), (TARGET, ts, rows["tmotif"])):
        for m, (a, b) in MOTIFS[name].items():
            first, last = max(a, base + start + 1), min(b, base + stop)
            if first <= last:
                ax.text(
                    (first + last) / 2 - (base + start + 1),
                    y,
                    m,
                    ha="center",
                    va="center",
                    fontsize=SMALL_PT,
                    color=MOTIF_TEXT[m],
                    fontweight="bold",
                )
    left = {
        "qaa": f"BCL-xL {qs + start + 1}",
        "qhp": "HP",
        "thp": "HP",
        "taa": f"BOK {ts + start + 1}",
    }
    right = {"qaa": f"{qs + stop}", "taa": f"{ts + stop}"}
    for key, txt in left.items():
        ax.text(-1, rows[key], txt, ha="right", va="center", fontsize=TEXT_PT)
    for key, txt in right.items():
        ax.text(stop - start, rows[key], txt, ha="left", va="center", fontsize=TEXT_PT)
    ax.set_xlim(-9, 54)
    ax.set_ylim(-0.6, 6.4)
    ax.axis("off")


def draw_key(ax):
    ax.axis("off")
    x = 0.0
    items = [(MOTIF_COLOUR[m], m + " motif") for m in ("BH4", "BH3", "BH1", "BH2")]
    items += [
        (CHAIN_MEMBER, "the two regions the chaining step tries to join"),
        (OTHER_REGION, "other matched regions of the pair"),
    ]
    for colour, label in items:
        ax.add_patch(Rectangle((x, 0.55), 0.012, 0.3, color=colour, lw=0, transform=ax.transAxes))
        ax.text(x + 0.016, 0.7, label, transform=ax.transAxes, va="center", fontsize=TEXT_PT)
        x += 0.016 + 0.0062 * len(label) + 0.02
    ax.add_patch(
        Rectangle(
            (0, 0.05),
            0.012,
            0.3,
            facecolor=HYDROPHOBIC_FILL,
            edgecolor="#707070",
            lw=OUTLINE_LW,
            transform=ax.transAxes,
        )
    )
    ax.text(
        0.016,
        0.2,
        "h, hydrophobic (AFGILMPVWY)",
        transform=ax.transAxes,
        va="center",
        fontsize=TEXT_PT,
    )
    ax.add_patch(
        Rectangle(
            (0.2, 0.05),
            0.012,
            0.3,
            facecolor="white",
            edgecolor="#707070",
            lw=OUTLINE_LW,
            transform=ax.transAxes,
        )
    )
    ax.text(
        0.216, 0.2, "p, polar (CDEHKNQRST)", transform=ax.transAxes, va="center", fontsize=TEXT_PT
    )
    ax.plot([0.383, 0.383], [0.07, 0.33], color="black", lw=TICK_LW, transform=ax.transAxes)
    ax.text(0.39, 0.2, "same HP letter", transform=ax.transAxes, va="center", fontsize=TEXT_PT)
    ax.add_patch(
        Rectangle(
            (0.48, 0.05), 0.012, 0.3, color=SHARED_WORD, alpha=0.45, lw=0, transform=ax.transAxes
        )
    )
    ax.text(
        0.496,
        0.2,
        "inside a 12-letter HP word both proteins share (a shared k-mer, k = 12)",
        transform=ax.transAxes,
        va="center",
        fontsize=TEXT_PT,
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--csv", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    seqs = read_fasta(args.fasta)
    n_residues = sum(map(len, seqs.values()))
    regions = pair_regions(args.csv, QUERY, TARGET)
    chain = first_chain(regions, n_residues, len(seqs[TARGET]))
    assert len(chain) == 2, chain
    t_sum = sum(normalised(region, n_residues, len(seqs[TARGET])) for region in chain)
    chain_e = math.exp(sum_ln_p(t_sum, len(chain))) * len(seqs)
    weak, strong = sorted(chain, key=lambda region: -region["region_ka_evalue"])
    # Panel b draws the strong region as two rows of 50 residues.
    assert strong["region_end"] - strong["region_start"] == 100, strong

    pf.use_style()
    h = 170
    fig = plt.figure(figsize=(pf.TWO_COLUMN_MM * pf.MM, h * pf.MM))
    ax_at = lambda top, height, left=0.02, width=0.96: fig.add_axes(
        [left, 1 - (top + height) / h, width, height / h]
    )
    key = ax_at(1, 10)
    over = ax_at(20, 48, left=0.06, width=0.92)
    s1 = ax_at(84, 24)
    s2 = ax_at(110, 24)
    wk = ax_at(145, 24)
    draw_key(key)
    draw_overview(over, seqs, regions, chain, chain_e)
    draw_residues(s1, seqs, strong, 0, 50)
    draw_residues(s2, seqs, strong, 50, 100)
    draw_residues(wk, seqs, weak, 0, weak["region_end"] - weak["region_start"])
    qh = hp(seqs[QUERY][strong["region_start"] : strong["region_end"]])
    th = hp(seqs[TARGET][strong["target_start"] : strong["target_end"]])
    n_diff = sum(a != b for a, b in zip(qh, th))
    n_same_aa = identical_residues(seqs, strong)
    shift = strong["region_start"] - strong["target_start"]
    text = lambda top, s: fig.text(0.04, 1 - top / h, s, fontsize=TEXT_PT, va="top")
    letter = lambda top, s: fig.text(
        0.005, 1 - top / h, s, fontsize=LETTER_PT, fontweight="bold", va="top"
    )
    text(
        12.5,
        f"kmerseek, BCL-xL (query) against the {len(seqs)} BCL-2-like test proteins (database); "
        f"HP (Lehninger), k = {K}\n--extend-mismatch-penalty 2, --ka-k 0.03 (K set by hand), "
        "--pr-same-from pair, chain gap 100, shift 50",
    )
    letter(19, "a")
    letter(79, "b")
    text(
        79.5,
        f"Strong region, E = {strong['region_ka_evalue']:.2g}: BOK numbers are {shift} "
        f"lower throughout, so BH1 faces BH1 and BH2 faces BH2; {n_diff} of {len(qh)} HP "
        f"letters differ; identical residues: {n_same_aa} of {len(qh)}",
    )
    letter(138, "c")
    wshift = weak["region_start"] - weak["target_start"]
    bh3 = MOTIFS[QUERY]["BH3"]
    text(
        138.5,
        f"Weak region, E = {weak['region_ka_evalue']:.0f}: BOK numbers are {wshift} lower. "
        f"At the strong region's shift ({shift} lower), BCL-xL's BH3 ({bh3[0]}-{bh3[1]}) "
        f"would face\nBOK {bh3[0] - shift}-{bh3[1] - shift}, which overlaps BOK's own BH3 "
        f"({MOTIFS[TARGET]['BH3'][0]}-{MOTIFS[TARGET]['BH3'][1]}). "
        f"Identical residues: {identical_residues(seqs, weak)} of "
        f"{weak['region_end'] - weak['region_start']}",
    )
    pf.save(fig, args.output)


if __name__ == "__main__":
    main()
