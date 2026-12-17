#!/usr/bin/env python3
"""Prepare identical release-comparison inputs and summarize their measured CSVs."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs/validation/evalues-0.5.0-0.6.0"
FASTA = ROOT / "tests/testdata/fasta"


def read_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    records = []
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                records.append([line[1:], ""])
            elif line:
                records[-1][1] += line
    return records


def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))


def prepare():
    out = DATA / "inputs"
    out.mkdir(parents=True, exist_ok=True)
    real = read_fasta(FASTA / "bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz")
    decoys = read_fasta(FASTA / "bcl2_25_shuffled_2mer_20x_seed1.fasta.gz")
    ced9 = read_fasta(FASTA / "ced9.fasta")
    assert len(real) == 25 and len(decoys) == 500 and len(ced9) == 1
    records, metadata = [], {}
    for i, (header, seq) in enumerate(real):
        name = f"real_{i:02}"
        records.append((name, seq))
        metadata[name] = dict(header=header, kind="real", parent=name, length=len(seq))
    queries = records + [("ced9", ced9[0][1])]
    metadata["ced9"] = dict(header=ced9[0][0], kind="real", parent="ced9", length=len(ced9[0][1]))
    for i, (header, seq) in enumerate(decoys):
        parents = [f"real_{j:02}" for j, (h, _) in enumerate(real) if header.startswith(h + "_shuffle")]
        assert len(parents) == 1, header
        name = f"decoy_{i:03}"
        records.append((name, seq))
        metadata[name] = dict(header=header, kind="decoy", parent=parents[0], length=len(seq))
    write_fasta(out / "bcl_queries.fasta", queries)
    write_fasta(out / "bcl_targets.fasta", records)
    for role, file in [("queries", "nb344_decoys_dspp_eln_dipeptide_r2.fasta"), ("targets", "nb344_targets_tbc1d10b_fmn2.fasta")]:
        write_fasta(out / f"repeat_{role}.fasta", [(h.split()[0], s) for h, s in read_fasta(FASTA / file)])
    (out / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    hashes = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(out.iterdir()) if f.is_file() and f.name != "sha256.json"}
    (out / "sha256.json").write_text(json.dumps(hashes, indent=2) + "\n")
    print(json.dumps({"queries": len(queries), "targets": len(records), "sha256": hashes}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["prepare"])
    args = parser.parse_args()
    prepare()
