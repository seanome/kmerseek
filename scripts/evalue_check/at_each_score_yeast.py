"""at_each_score.py with yeast as the database.

usage: at_each_score_yeast.py RUNS_DIR QUERIES_DIR SETTING [SETTING ...] > at_each_score.tsv

Three chance query sets instead of four, so a setting has 30 readings: shuffled and reversed
E. coli on yeast, and random sequences on a random database of yeast's size. Run it beside
PR 198's scripts.
"""

import sys

import at_each_score

at_each_score.ALL_SETS = {
    "random on random": ("ecoli.sub8.random", "yeast.random_db"),
    "shuffled E. coli on yeast": ("ecoli.sub8.shuffled", "yeast"),
    "reversed E. coli on yeast": ("ecoli.sub8.reversed", "yeast"),
}

if __name__ == "__main__":
    at_each_score.main(*sys.argv[1:])
