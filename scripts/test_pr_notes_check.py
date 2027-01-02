"""Tests of the "PR notes" check, the Python script inside .github/workflows/pr-learned.yml."""

import os
import re
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

GITHUB = Path(__file__).parents[1] / ".github"
WORKFLOW = (GITHUB / "workflows" / "pr-learned.yml").read_text()
TEMPLATE = (GITHUB / "pull_request_template.md").read_text()
SCRIPT = textwrap.dedent(re.search(r"<<'EOF'\n(.*?)^ *EOF$", WORKFLOW, flags=re.M | re.S)[1])

WHY = "## Why this PR (Olga)\n\n"
LEARNED = "## What I learned (Olga)\n\n"
CLAUDE = "> [!NOTE]\n> Written by Claude Code (Opus 5.6) at olgabot's request.\n\n"
CODEX = "> Written by Codex (GPT-6) at olgabot's request.\n\n"
DIAGRAM = "```mermaid\nflowchart LR\n    a --> b\n```\n"
REST = "## Inputs, transformations, and outputs\n\n" + DIAGRAM
EMPTY = "::error::Olga fills in before merging, below the hidden <!-- --> text: "
GOOD = "Why and What I learned are filled in, and they come first.\n"


def body(why="CI takes 20 minutes.", learned="It now takes 5.", above="", rest=REST):
    return f"{above}{WHY}{why}\n\n{LEARNED}{learned}\n\n{rest}"


def check(text):
    """Run the check on a description. Returns what it prints."""
    env = {**os.environ, "BODY": text}
    run = subprocess.run([sys.executable, "-c", SCRIPT], env=env, capture_output=True, text=True)
    assert run.stderr == ""
    assert run.returncode == (1 if "::error::" in run.stdout else 0)
    return run.stdout


def filled_template():
    """The template with a line of Olga's under each of her two headings."""
    for heading in (WHY, LEARNED):
        assert TEMPLATE.count(heading) == 1
    return TEMPLATE.replace(WHY, WHY + "CI is slow.\n\n").replace(LEARNED, LEARNED + "Less.\n\n")


@pytest.mark.parametrize(
    "text",
    [
        body(),
        body().replace("\n", "\r\n"),
        filled_template(),
        CLAUDE + filled_template(),
        body(above=CLAUDE),
        body(above=CLAUDE + CODEX),
        body(above="_Written by Codex (GPT-6) at olgabot's request._\n\n"),
        body(learned="PR 209 needs this, so it is required before merging."),
        body(learned="Olga's section is a TODO in 14 of 25 PRs."),
        body(why="# of CI jobs that compile from scratch is too high."),
        body(why="```kmerseek calibrate``` takes 3 hours."),
        body(why="Agents lose the `<!--` of the placeholder."),
        body(learned="Two things.\n\n### Speed\n\nIt is faster."),
        body(learned="```\n## not a heading\n```"),
        body(learned="![plot](https://example.org/plot.png)"),
    ],
)
def test_passes(text):
    assert check(text) == GOOD


@pytest.mark.parametrize(
    "answer",
    [
        "",
        "<!-- Olga fills this in. -->",
        "<!-- An answer typed inside the hidden text. -->",
        "_TODO_",
        "TODO (Olga)",
        "_to be written by Olga_",
        "_(for Olga to fill in)_",
        "Olga fills this in.",
        "...",
        "Olga fills this in. One line is enough here: the headline finding. -->",
        DIAGRAM,
        "# Summary\n\nFaster CI.",
        "### In plain English\n\nFaster CI.",
    ],
)
def test_not_an_answer(answer):
    assert check(body(learned=answer)) == EMPTY + "What I learned (Olga)\n"


def test_untouched_template():
    assert check(TEMPLATE) == EMPTY + "Why this PR (Olga), What I learned (Olga)\n"


@pytest.mark.parametrize("text", ["", REST])
def test_missing_headings(text):
    assert check(text) == (
        "::error::Add the missing headings, copied from .github/pull_request_template.md:"
        " Why this PR (Olga), What I learned (Olga)\n"
    )


def test_one_missing_heading():
    assert check(f"{WHY}CI is slow.\n\n{REST}") == (
        "::error::Add the missing headings, copied from .github/pull_request_template.md:"
        " What I learned (Olga)\n"
    )


def test_lost_end_of_comment_hides_the_next_heading():
    text = f"{WHY}<!-- CI is slow.\n\n{LEARNED}<!-- Olga fills this in. -->\n\nLess.\n"
    assert check(text) == (
        "::error::Close the hidden comment (-->) or code block above: What I learned (Olga)\n"
    )


@pytest.mark.parametrize("text", [f"~~~\n{body()}~~~\n", f"<!--\n{body(rest='')}-->\n"])
def test_both_headings_hidden(text):
    assert check(text) == (
        "::error::Close the hidden comment (-->) or code block above:"
        " Why this PR (Olga), What I learned (Olga)\n"
    )


@pytest.mark.parametrize(
    "above, line",
    [
        ("Fix the cache key\n\n", "Fix the cache key"),
        ("The note Written by Claude is gone.\n\n", "The note Written by Claude is gone."),
        (CLAUDE + "> [!WARNING]\n> Not finished.\n\n", "> [!WARNING]"),
        (CLAUDE + DIAGRAM + "\n", "(diagram)"),
    ],
)
def test_something_above(above, line):
    assert check(body(above=above)) == f"::error::Move this below Olga's two sections: {line!r}\n"


@pytest.mark.parametrize(
    "text",
    [
        REST + "\n" + body(rest=""),
        REST + "\n" + body(rest="").replace("## Why", "##  Why"),
        f"{LEARNED}It now takes 5.\n\n{WHY}CI takes 20 minutes.\n",
        f"{WHY}CI is slow.\n\n{REST}\n{LEARNED}Less.\n",
    ],
)
def test_not_the_first_two_headings(text):
    assert check(text) == (
        "::error::Make these the first two headings: Why this PR (Olga), What I learned (Olga)\n"
    )
