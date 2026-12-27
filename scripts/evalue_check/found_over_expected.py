#!/usr/bin/env python3
"""Count the query-target pairs a search finds, over the number its E-values promise.

    python found_over_expected.py --hits OUT.csv --queries Q.fasta [--own-species DB.fasta \
        --source-queries ecoli.sub8.fasta] [--query-labels Q.tsv --target-labels T.tsv] \
        [--uncorrected] > OUT.tsv

A pair counts at a cutoff c when its lowest region_evalue is at most c. Expected is c times the
queries searched, with those that found nothing. 1 means the E-values are right; above 1 means
they are too low.

--own-species: the queries were made from the database's own proteins, so leave out each pair
whose target is the query's source protein or has the source protein's sequence. The source
sequences come from --source-queries, the real proteins in the same order as --queries.
Do not use it for a random database, where no target is related to a query.

--query-labels and --target-labels: UniProt tables with the accession, the Pfam, InterPro,
PANTHER, eggNOG and OrthoDB identifiers, and the transmembrane features. (UniProt 2026_04 no
longer lists KEGG Orthology.) A pair is annotated when its proteins share an identifier. Pairs are
then split into annotated, unannotated_membrane (both proteins have a transmembrane feature),
unannotated_other, and unannotated (the last two together), and expected is multiplied by the
share of all query-target pairs in that class.

--uncorrected: read region_ka_evalue where region_evalue is it times the factor for whole raw scores
(region_evalue_source ka_step), so the readings are those without that correction.
"""

import argparse
import csv
import gzip
import sys
from collections import defaultdict

from make_queries import read_fasta

CUTOFFS = (10.0, 1.0, 0.1)
LENGTHS = (("under 150", 150), ("150 to 299", 300), ("300 to 499", 500))
GROUPS = ("pooled", *(label for label, _ in LENGTHS), "500 and more")
ID_COLUMNS = ("Pfam", "InterPro", "PANTHER", "eggNOG", "OrthoDB")
COLUMNS = (
    "class",
    "cutoff",
    "group",
    "queries",
    "pairs",
    "expected",
    "found_over_expected",
)


def length_group(length):
    return next((label for label, end in LENGTHS if length < end), "500 and more")


def found_over_expected(pairs, cutoff, n_queries, share=1.0):
    expected = cutoff * n_queries * share
    return pairs / expected if expected else float("nan")


def lowest_evalues(rows, uncorrected=False):
    """(query, target) to the lowest region_evalue of the pair, or see --uncorrected."""
    lowest = {}
    for row in rows:
        pair = row["query_name"], row["target_name"]
        plain = uncorrected and row["region_evalue_source"] == "ka_step"
        evalue = float(row["region_ka_evalue" if plain else "region_evalue"])
        if evalue < lowest.get(pair, float("inf")):
            lowest[pair] = evalue
    return lowest


def own_pairs(queries, sources, database):
    """Pairs whose target is the query's source protein or has the same sequence."""
    if [h for h, _ in queries] != [h for h, _ in sources]:
        raise ValueError("--source-queries and --queries do not list the same proteins")
    by_sequence = defaultdict(set)
    for name, sequence in database:
        by_sequence[sequence].add(name)
    return {(q, t) for q, s in sources for t in by_sequence[s] | {q}}


def accession(name):
    """P0A7B8 from 'sp|P0A7B8|HSLV_ECOLI ATP-dependent ...'."""
    first = name.split()[0]
    return first.split("|")[1] if first.count("|") >= 2 else first


def read_labels(path):
    """Accession to (set of identifiers, has a transmembrane feature)."""
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        missing = {"Entry", "Transmembrane", *ID_COLUMNS} - set(reader.fieldnames)
        if missing:
            raise ValueError(f"{path} has no column {sorted(missing)}")
        return {
            row["Entry"]: (
                {(c, i) for c in ID_COLUMNS for i in row[c].split(";") if i.strip()},
                bool(row["Transmembrane"].strip()),
            )
            for row in reader
        }


class Labels:
    """The annotation class of every query-target pair."""

    def __init__(self, query_labels, target_labels, target_names):
        self.queries = query_labels
        self.targets = {t: target_labels[accession(t)] for t in target_names}
        self.with_id = defaultdict(set)
        for name, (ids, _) in self.targets.items():
            for i in ids:
                self.with_id[i].add(name)
        self.membrane = {t for t, (_, membrane) in self.targets.items() if membrane}

    def classify(self, query, target):
        ids, membrane = self.queries[accession(query)]
        target_ids, target_membrane = self.targets[target]
        if ids & target_ids:
            return "annotated"
        both = membrane and target_membrane
        return "unannotated_membrane" if both else "unannotated_other"

    def shares(self, query_names):
        """Share of all pairs of these queries with every target, by class."""
        counts = dict.fromkeys(
            ("annotated", "unannotated_membrane", "unannotated_other"), 0
        )
        for query in query_names:
            ids, membrane = self.queries[accession(query)]
            related = set().union(*(self.with_id.get(i, ()) for i in ids))
            both = len(self.membrane - related) if membrane else 0
            counts["annotated"] += len(related)
            counts["unannotated_membrane"] += both
            counts["unannotated_other"] += len(self.targets) - len(related) - both
        total = len(query_names) * len(self.targets)
        shares = {name: n / total if total else 0.0 for name, n in counts.items()}
        shares["unannotated"] = (
            shares["unannotated_membrane"] + shares["unannotated_other"]
        )
        return shares


def table(lowest, queries, left_out=frozenset(), labels=None):
    """One row for each class, cutoff and query-length group."""
    group_of = {name: length_group(len(sequence)) for name, sequence in queries}
    if len(group_of) != len(queries):
        raise ValueError("two queries share a name")
    members = {g: [q for q in group_of if g in ("pooled", group_of[q])] for g in GROUPS}
    shares = {g: labels.shares(members[g]) if labels else {"all": 1.0} for g in GROUPS}
    pairs = defaultdict(int)
    for (query, target), evalue in lowest.items():
        if (query, target) in left_out:
            continue
        kind = labels.classify(query, target) if labels else "all"
        kinds = [kind, "unannotated"] if kind.startswith("unannotated") else [kind]
        for cutoff in CUTOFFS:
            if evalue <= cutoff:
                for k in kinds:
                    pairs[k, cutoff, "pooled"] += 1
                    pairs[k, cutoff, group_of[query]] += 1
    rows = []
    for kind in shares["pooled"]:
        for cutoff in CUTOFFS:
            for group in GROUPS:
                n, share = len(members[group]), shares[group][kind]
                found = pairs[kind, cutoff, group]
                ratio = found_over_expected(found, cutoff, n, share)
                rows.append((kind, cutoff, group, n, found, cutoff * n * share, ratio))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--hits", required=True, help="search output, .csv or .csv.gz")
    parser.add_argument("--queries", required=True)
    parser.add_argument("--own-species", metavar="DB.fasta")
    parser.add_argument("--source-queries", metavar="SUB8.fasta")
    parser.add_argument("--query-labels")
    parser.add_argument("--target-labels")
    parser.add_argument("--uncorrected", action="store_true")
    parser.add_argument("--database", help="database FASTA, needed with labels")
    args = parser.parse_args()
    if bool(args.own_species) != bool(args.source_queries):
        parser.error("--own-species and --source-queries go together")
    if (
        len({bool(args.query_labels), bool(args.target_labels), bool(args.database)})
        != 1
    ):
        parser.error("--query-labels, --target-labels and --database go together")

    csv.field_size_limit(sys.maxsize)
    queries = read_fasta(args.queries)
    opener = gzip.open if args.hits.endswith(".gz") else open
    with opener(args.hits, "rt", newline="") as f:
        lowest = lowest_evalues(csv.DictReader(f), args.uncorrected)
    strangers = {q for q, _ in lowest} - {h for h, _ in queries}
    if strangers:
        parser.error(f"hits from queries not in --queries: {sorted(strangers)[:3]}")
    left_out = labels = None
    if args.own_species:
        left_out = own_pairs(
            queries, read_fasta(args.source_queries), read_fasta(args.own_species)
        )
    if args.database:
        names = [h for h, _ in read_fasta(args.database)]
        labels = Labels(
            read_labels(args.query_labels), read_labels(args.target_labels), names
        )
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(COLUMNS)
    for *key, expected, ratio in table(
        lowest, queries, left_out or frozenset(), labels
    ):
        writer.writerow([*key, f"{expected:.4f}", f"{ratio:.4f}"])


if __name__ == "__main__":
    main()
