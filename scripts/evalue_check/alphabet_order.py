"""The one order in which every table and figure shows kmerseek's alphabets, set by Olga.

Top to bottom, with a gap between groups. Alphabets without data are left out; the rest keep
this order. An alphabet that is not listed raises an error, so a new one gets its place here.
"""

GROUPS = (
    ("20 letters", ("protein20",)),
    ("12–18 letters", ("massspec18", "uniprot18", "hsdm17", "wass14", "mmseqs12", "sdm12")),
    (
        "4–8 letters",
        (
            "funcgroups8",
            "gbmr7",
            "dayhoff6",
            "aro_hyd_arg_chg_pol5",
            "wwmj5",
            "aro_hyd_chg_pol4",
            "gbmr4",
            "polarity4",
        ),
    ),
    (
        "2–3 letters",
        (
            "hp_lehninger_hpc3",
            "hp_pbotc_1st_ed_hpc3",
            "hp_kyte_doolittle2",
            "hp_lehninger2",
            "hp_lehninger_c_nonpolar2",
            "hp_pbotc_1st_ed2",
            "hp_thomas_dill2",
            "hp_thomas_dill_no_c2",
        ),
    ),
    ("control", ("cys2",)),
)
ORDER = tuple(name for _, names in GROUPS for name in names)


def position(alphabet):
    """Sort key: 0 for protein20 at the top."""
    if alphabet not in ORDER:
        raise ValueError(f"{alphabet} has no place in alphabet_order.py: add it to GROUPS")
    return ORDER.index(alphabet)
