"""The one order in which alphabets are shown, in every figure and table.

Top to bottom, most letters first, in five groups with a heading and a gap between them. An
alphabet that is not listed raises an error, so it cannot be left out of a figure unnoticed.
"""

GROUPS = (
    ("20 letters", ("protein20",)),
    ("12\u201318 letters", ("massspec18", "uniprot18", "hsdm17", "wass14", "mmseqs12", "sdm12")),
    ("4\u20138 letters", ("funcgroups8", "gbmr7", "dayhoff6", "aro_hyd_arg_chg_pol5", "wwmj5",
                     "aro_hyd_chg_pol4", "gbmr4", "polarity4")),
    ("2\u20133 letters", ("hp_lehninger_hpc3", "hp_pbotc_1st_ed_hpc3", "hp_kyte_doolittle2",
                     "hp_lehninger2", "hp_lehninger_c_nonpolar2", "hp_pbotc_1st_ed2",
                     "hp_thomas_dill2", "hp_thomas_dill_no_c2")),
    ("control", ("cys2",)),
)  # fmt: skip
ORDER = tuple(alphabet for _, group in GROUPS for alphabet in group)


def rank(alphabet):
    """Place of an alphabet in the order, from 0."""
    if alphabet not in ORDER:
        raise ValueError(f"{alphabet!r} is not in alphabet_order.GROUPS; add it there")
    return ORDER.index(alphabet)


def in_order(alphabets):
    """The alphabets, each once, in the order they are shown."""
    return sorted(set(alphabets), key=rank)


def layout(row_counts):
    """Heights of rows, counted downwards, for {alphabet: number of rows}.

    Returns ({alphabet: [height, ...]}, [(height, group heading), ...], height below the last row).
    """
    shown = in_order(row_counts)
    heights, headings, y = {}, [], 0.0
    for name, group in GROUPS:
        members = [a for a in group if a in shown]
        if not members:
            continue
        headings.append((y, name))
        y += 1
        for alphabet in members:
            heights[alphabet] = [y + i for i in range(row_counts[alphabet])]
            y += row_counts[alphabet]
        y += 0.3
    return heights, headings, y


def draw_headings(ax, headings):
    """Write the group headings in the column of the row labels."""
    for y, name in headings:
        ax.text(-0.01, y, name, transform=ax.get_yaxis_transform(), ha="right", va="center",
                style="italic", color="#5a5a5a", clip_on=False)  # fmt: skip
