"""Check a kmerseek release image's test outputs, step by step.

check_release_image.sh runs this with `python3 -I` in three steps:

  preflight <inputs.tar.gz> <version> <commit>
      Before the image is pulled: the version looks like 0.6.1, the commit is 40 hex
      digits, and the inputs archive was made by `git archive` from that commit.
  labels <image-metadata.json> <version.txt> <version> <commit>
      After `apptainer inspect`: the image's version and revision labels equal the
      expected ones, and its binary prints the expected version (it prints no commit).
  results <job folder>
      After the searches: the default and uncapped outputs agree and give 0.6.1's pair
      and row counts, the CED-9 search
      equals the committed fixture in every column, and the chained BCL-xL/BOK search
      gives the value the CLI test pins. Writes pairs.tsv into the job folder.

The labels are typed at build time, so they say what the builder claims. What ties the
image to 0.6.1's code is the chained search: 0.6.0 drops the BCL-xL/BOK pair there.
The pair counts, the expected chained values and the 0.6 defaults checked below (E <= 10
default cutoff, pr_same_from region-length-scaled, three removed columns) belong to 0.6.1;
a release that changes any of them updates this file in its release PR, so an older image
is checked with the scripts at the commit its validation record names.
"""

import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import re
import sys
import tarfile

ALPHABETS = (("hp_lehninger2", 12), ("gbmr4", 10), ("protein20", 5))
DEFAULT_MAX_EVALUE = 10.0
DEFAULT_PR_SAME_FROM = "region-length-scaled"
REMOVED_COLUMNS = {"query_poisson_pvalue", "region_poisson_score", "region_tail_probability"}
FIXTURE = "scripts/testdata/ced9_vs_bcl2_25.hp.k12.search.csv"
# 0.6.1's counts for the 25 proteins against themselves (docs/validation/0.6.1/image/
# pairs.tsv, the same as 0.6.0's): pairs at E <= 10, pairs with no cutoff, and their rows.
PAIR_COUNTS = {
    "hp_lehninger2": (217, 590, 4605, 9828),
    "gbmr4": (210, 572, 3002, 8338),
    "protein20": (32, 32, 66, 66),
}
# From test_cli_chaining_never_drops_a_pair (src/rust/tests/test_cli.rs): 25 proteins
# against themselves, hp k12, --max-evalue 1e-3, chained. 14 pairs; 112 rows of one
# region and 1 chain of two; BCL-xL (B2CL1) against BOK at the value below.
CHAIN_PAIRS = 14
CHAIN_ROWS_BY_MEMBERS = {1: 112, 2: 1}
CHAIN_B2CL1_BOK_EVALUE = 0.000_470_471_629_575_944_74
# Numbers in the CED-9 and chained outputs agree to 1 part in a billion; Linux and macOS
# differ only in the last bits (at most 5.7e-16 relative). Whole numbers must match as text.
REL_TOL = 1e-9
INTEGER = re.compile(r"-?[0-9]+")


def check(condition, message):
    """Stop with a message; unlike assert, this cannot be switched off by -O."""
    if not condition:
        sys.exit(f"FAILED: {message}")


def check_formats(version, commit):
    check(re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", version),
          f"version {version!r} is not of the form 0.6.1")
    check(re.fullmatch(r"[0-9a-f]{40}", commit),
          f"commit {commit!r} is not 40 lower-case hex digits")


def preflight(archive, version, commit):
    check_formats(version, commit)
    try:
        # gzip only: the shell unpacks it with `tar -xzf`.
        with tarfile.open(archive, "r:gz") as tar:
            recorded = tar.pax_headers.get("comment")
    except tarfile.ReadError as error:
        sys.exit(f"FAILED: {archive} is not a gzip tar archive ({error})")
    check(recorded == commit,
          f"{archive} was made from commit {recorded}, expected {commit}")
    print(f"inputs archive made from {commit}")


def labels(metadata_path, version_path, version, commit):
    check_formats(version, commit)
    found = json.loads(Path(metadata_path).read_text())["data"]["attributes"]["labels"]
    for name, expected in (("revision", commit), ("version", version)):
        value = found.get(f"org.opencontainers.image.{name}")
        check(value == expected, f"image {name} label is {value!r}, expected {expected!r}")
    printed = Path(version_path).read_text().strip()
    check(printed == f"kmerseek {version}",
          f"the image's binary prints {printed!r}, expected 'kmerseek {version}'")
    print(f"image labels say {version} at {commit}; the binary prints {version}")


def rows(path):
    with Path(path).open() as handle:
        reader = csv.DictReader(handle)
        repeated = sorted(n for n, c in Counter(reader.fieldnames or []).items() if c > 1)
        check(not repeated, f"{Path(path).name} repeats the column(s) {repeated}")
        return list(reader)


def row_key(row):
    return tuple(sorted(row.items()))


def check_unique(data, name):
    repeated = [k for k, n in Counter(map(row_key, data)).items() if n > 1]
    check(not repeated, f"{name} has {len(repeated)} rows written more than once")


def evalue(row):
    return float(row["region_evalue"]) if row["region_evalue"] else math.inf


def best_per_pair(data):
    best = {}
    for r in data:
        pair = (r["query_md5"], r["target_md5"])
        best[pair] = min(best.get(pair, math.inf), evalue(r))
    return best


def check_alphabet(root, alphabet, ksize):
    uncapped = rows(root / f"{alphabet}.all.csv")
    kept = rows(root / f"{alphabet}.default.csv")
    check(uncapped and kept, f"{alphabet}: a search wrote no rows")
    for name, data in (("default", kept), ("uncapped", uncapped)):
        check_unique(data, f"{alphabet} {name} output")
    settings = {(r["moltype"], int(r["ksize"]), int(r["scaled"])) for r in uncapped + kept}
    check(settings == {(alphabet, ksize, 1)}, f"{alphabet}: rows report {settings}")
    sources = {r["pr_same_from"] for r in uncapped}
    check(sources == {DEFAULT_PR_SAME_FROM}, f"{alphabet}: pr_same_from is {sources}")
    check(all(r["query_md5"] != r["target_md5"] for r in uncapped),
          f"{alphabet}: a protein was reported against itself")
    removed = REMOVED_COLUMNS & uncapped[0].keys()
    check(not removed, f"{alphabet}: removed columns are back: {sorted(removed)}")
    expected = {p for p, e in best_per_pair(uncapped).items() if e <= DEFAULT_MAX_EVALUE}
    found = {(r["query_md5"], r["target_md5"]) for r in kept}
    check(found == expected, f"{alphabet}: default output keeps {len(found)} pairs, "
          f"the uncapped output has {len(expected)} with E <= {DEFAULT_MAX_EVALUE:g}; "
          f"kept but not expected: {named(found - expected, uncapped + kept)}; "
          f"expected but not kept: {named(expected - found, uncapped)}")
    wanted = [r for r in uncapped if (r["query_md5"], r["target_md5"]) in expected]
    check(Counter(map(row_key, kept)) == Counter(map(row_key, wanted)),
          f"{alphabet}: default rows differ from the uncapped rows of the same pairs")
    counts = (len(found), len(best_per_pair(uncapped)), len(kept), len(uncapped))
    check(counts == PAIR_COUNTS[alphabet],
          f"{alphabet}: pairs (default, no cutoff) and rows (default, no cutoff) are "
          f"{counts}, 0.6.1 gives {PAIR_COUNTS[alphabet]}")
    return (alphabet, ksize, *counts)


def named(pairs, data, show=3):
    """The first few pairs as 'query -> target', for a failure message."""
    names = {(r["query_md5"], r["target_md5"]): f"{r['query_name']} -> {r['target_name']}" for r in data}
    listed = [names.get(p, f"{p[0]} -> {p[1]}") for p in sorted(pairs)[:show]]
    return ", ".join(listed) + (f" and {len(pairs) - show} more" if len(pairs) > show else "") or "none"


def same_value(actual, expected):
    if actual == expected:
        return True
    if INTEGER.fullmatch(expected):
        return False
    try:
        return math.isclose(float(actual), float(expected), rel_tol=REL_TOL)
    except ValueError:
        return False


def check_fixture(root):
    actual, expected = rows(root / "fixture.csv"), rows(root / FIXTURE)
    check(actual, "the CED-9 search wrote no rows")
    check(list(actual[0]) == list(expected[0]), "CED-9 output columns differ from the fixture's")
    check_unique(actual, "CED-9 output")
    check(len(actual) == len(expected),
          f"CED-9 output has {len(actual)} rows, the fixture {len(expected)}")
    key = lambda r: (r["query_md5"], r["target_md5"], r["region_start"], r["region_end"],
                     r["target_start"], r["target_end"])
    for a, e in zip(sorted(actual, key=key), sorted(expected, key=key)):
        for column in e:
            check(same_value(a[column], e[column]),
                  f"CED-9 row {key(e)}: {column} is {a[column]!r}, fixture {e[column]!r}")
    targets = len({r["target_md5"] for r in expected})
    return f"CED-9 search: all {len(expected)} fixture rows ({targets} targets) match in every column"


def check_chain(root):
    data = rows(root / "chain.csv")
    check_unique(data, "chained output")
    members = Counter(int(r["region_n_chained"]) for r in data)
    check(dict(members) == CHAIN_ROWS_BY_MEMBERS,
          f"chained output rows by region count are {dict(members)}, "
          f"expected {CHAIN_ROWS_BY_MEMBERS}")
    lowest = {}
    for r in data:
        pair = (r["query_name"], r["target_name"])
        lowest[pair] = min(lowest.get(pair, math.inf), evalue(r))
    check(len(lowest) == CHAIN_PAIRS, f"chained output has {len(lowest)} pairs, expected {CHAIN_PAIRS}")
    bok = [e for (q, t), e in lowest.items() if "B2CL1" in q and "BOK_" in t]
    check(len(bok) == 1, "chained output has no BCL-xL (B2CL1) against BOK pair")
    check(math.isclose(bok[0], CHAIN_B2CL1_BOK_EVALUE, rel_tol=REL_TOL),
          f"BCL-xL against BOK has E = {bok[0]!r}, expected {CHAIN_B2CL1_BOK_EVALUE!r}")
    return f"chained search: {CHAIN_PAIRS} pairs, BCL-xL against BOK kept at E = {bok[0]:.3g}"


def results(root):
    root = Path(root)
    counts = [check_alphabet(root, alphabet, ksize) for alphabet, ksize in ALPHABETS]
    lines = [f"{a}: {kept}/{total} pairs retained; default cutoff and complete pair output correct"
             for a, _, kept, total, _, _ in counts]
    lines += [check_fixture(root), check_chain(root)]
    with (root / "pairs.tsv").open("w") as handle:
        handle.write("alphabet\tk\tdefault_pairs\tuncapped_evalue_pairs\tdefault_rows\tuncapped_evalue_rows\n")
        for row in counts:
            handle.write("\t".join(map(str, row)) + "\n")
    print("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    steps = parser.add_subparsers(dest="step", required=True)
    for name, args in (("preflight", ["archive", "version", "commit"]),
                       ("labels", ["metadata", "version_txt", "version", "commit"]),
                       ("results", ["root"])):
        step = steps.add_parser(name)
        for arg in args:
            step.add_argument(arg)
    a = parser.parse_args()
    if a.step == "preflight":
        preflight(a.archive, a.version, a.commit)
    elif a.step == "labels":
        labels(a.metadata, a.version_txt, a.version, a.commit)
    else:
        results(a.root)


if __name__ == "__main__":
    main()
