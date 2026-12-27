"""pass_95_percent.py: two readings of 40 above the limit pass, three do not."""

from pass_95_percent import table


def row(rule, above, distance):
    """Real rows of hp_lehninger2, k = 19 and polarity4 look like this; only the counts vary."""
    values = dict(alphabet="hp_lehninger2", ksize="19", lambda_rule=rule, mask="plain")
    for side in ("before", "after"):
        values |= {f"above_limit_{side}": above, f"distance_{side}": distance}
    return values


def test_two_above_pass_three_do_not_and_no_fit_does_not():
    rows = [
        row("region-scaled", "2", "0.300"),
        row("region-database", "3", "0.100"),
        row("region-length-scaled", "0", "0.400"),
        row("none", "", ""),
    ]
    first = ("region-scaled", "plain", "2", "0.300")
    assert list(table(rows)) == [
        ("hp_lehninger2", 19, "every-score", 4, 2, *first),
        ("hp_lehninger2", 19, "seed", 4, 2, *first),
    ]


def test_no_passing_setting_leaves_the_first_empty():
    (_, seed) = table([row("region-scaled", "3", "0.1")])
    assert seed == ("hp_lehninger2", 19, "seed", 1, 0, "", "", "", "")
