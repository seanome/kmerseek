"""The walk replay agrees with the CLI test `test_cli_search_extend_mismatch_penalty`."""

import json
import os

import pytest

from plot_extension_rounding import CASES, draw, left_walk, read_proteins
from plot_xdrop_walk import class_agreement, plot_walk, title_line, walk, walk_both_ways

FIXTURE = os.path.join(os.path.dirname(__file__), "testdata", "bcl2_vs_ced9.hp.k12.pair.json")


@pytest.fixture
def pair():
    with open(FIXTURE) as handle:
        return json.load(handle)


def test_bh1_seed_grows_seven_right_and_none_left(pair):
    (left_kept, left_steps), (right_kept, right_steps) = walk_both_ways(pair, pair["regions"][0])
    assert (left_kept, right_kept) == (0, 7)
    assert [s for _, _, s in left_steps] == [-2, -4, -3, -5, -7, -6, -8, -10]
    assert [s for _, _, s in right_steps] == [-2, -1, 0, -2, -1, 0, 1, -1, -3, -5, -7, -6, -8]
    # The walk starts at the seed edge and stops once it is more than 8 below its best.
    assert (left_steps[0][0], left_steps[-1][0]) == (137, 130)
    assert (right_steps[0][0], right_steps[-1][0]) == (157, 169)


def test_a_penalty_above_the_margin_stops_at_the_first_mismatch(pair):
    (left_kept, left_steps), (right_kept, right_steps) = walk_both_ways(
        pair, pair["regions"][0], penalty=9.0
    )
    assert (left_kept, right_kept) == (0, 0)
    assert ([s for _, _, s in left_steps], [s for _, _, s in right_steps]) == ([-9], [-9])


@pytest.mark.parametrize(("mismatches", "expected"), [(4, 25), (5, 1)])
def test_a_drop_equal_to_a_decimal_margin_does_not_end_the_walk(mismatches, expected):
    """Same case as `test_xdrop_walk_survives_a_drop_equal_to_a_decimal_margin` in search.rs:
    four mismatches at 0.142 drop the score by the margin of 0.568, and a fifth goes past it.
    The walk keeps 1 match + 4 mismatches + 20 matches, or only the first match."""
    query = "+" + "-" * mismatches + "+" * 20
    target = "+" * len(query)
    positions = range(len(query))
    kept, _ = walk(query, target, zip(positions, positions), penalty=0.142, xdrop=0.568)
    assert kept == expected


def test_a_tie_with_the_best_is_not_a_new_best():
    """Same case as `test_positions_kept_ignores_a_tie_with_the_best` in search.rs."""
    query = "--+--+-+"
    positions = range(len(query))
    kept, _ = walk(query, "+" * len(query), zip(positions, positions), penalty=0.6, xdrop=8.0)
    assert kept == 0


def test_an_ambiguous_residue_agrees_with_either_reading():
    """Same case as `test_xdrop_walk_counts_an_ambiguous_residue_as_agreeing` in search.rs: B
    is D or N, which sdm12 puts in classes of their own."""
    agree = class_agreement({"D": "D", "N": "N", "K": "EKQ"})
    kept, _ = walk("BBB", "DDN", zip(range(3), range(3)), penalty=1.0, xdrop=2.0, agree=agree)
    assert kept == 3
    assert not agree("B", "K")


@pytest.mark.parametrize(
    ("case", "starts"), [(CASES[0], (53, 59)), (CASES[1], (163, 151))], ids=["margin", "tie"]
)
def test_rounding_would_move_the_start_of_two_real_regions(case, starts):
    """The starts that search.rs asserts, with the allowance for rounding and without."""
    proteins = read_proteins()
    assert (left_walk(case, proteins)[0], left_walk(case, proteins, rounding=0.0)[0]) == starts
    assert len(draw(proteins).axes) == 4


def test_labels_say_how_far_each_side_climbed(pair):
    """At 0.142 and 0.568 the left side of BH1 climbs above 0, so its label gives its best."""
    fig = plot_walk(pair, pair["regions"][0], penalty=0.142, xdrop=0.568)
    ax = fig.axes[1]
    texts = [text.get_text() for text in ax.texts]
    assert "best +3.58: keeps 15" in texts
    assert "stops 0.71 below its best" in texts
    assert ax.get_ylim()[1] > 22.876  # the best score on the right side


def test_title_states_both_sides(pair):
    assert title_line(pair, 0, 7, 2.0, 8.0).startswith(
        "The walk grows the seed 7 residues to the right and 0 to the left (BCL2_HUMAN vs CED9_CAEEL"
    )


def test_figure_has_the_letters_and_score_panels(pair):
    fig = plot_walk(pair, pair["regions"][0])
    assert [ax.get_ylabel() for ax in fig.axes] == ["", "running score"]
    assert fig.axes[1].get_xlabel() == "position in BCL2_HUMAN (0-based, as in the CSV)"
