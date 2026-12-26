"""Keep exact calibration counts and the decision reported by the binary."""

import csv
from pathlib import Path
import re
import sys


def collect(directory):
    draw = int((directory / "draw").read_text())
    digest = (directory / "hash").read_text().split()[0]
    for path in sorted(directory.glob("*.log")):
        text = path.read_text()
        if "Indexing completed successfully!" not in text:
            raise ValueError(path)
        rec = dict(draw=draw, database_sha256=digest, alphabet=path.stem)
        if "nothing stored" in text:
            n, m = re.search(
                r"200 queries gave (\d+) regions and 200 shuffled queries gave (\d+) chance regions",
                text,
            ).groups()
            yield dict(
                rec,
                regions=n,
                shuffled=m,
                stop="",
                k="",
                r="",
                query_residues="",
                database_residues="",
                counts="",
                reference="",
                selected="",
            )
            continue
        rows = list(csv.DictReader(path.with_suffix(".csv").open()))
        first = rows[0]
        assert first["pr_same_from"] == "region-length-scaled"
        assert first["n_queries"] == first["n_reference_queries"] == "200"
        assert first["bin_width"] == "0.5"
        assert all(float(b["x"]) - float(a["x"]) == 0.5 for a, b in zip(rows, rows[1:]))

        def series(key):
            return " ".join(
                str(int(2 * float(a["x"]))) + ":" + a[key] for a in rows if a[key]
            )

        stop = re.search(r"relatives from x ([\d.]+)", text)
        assert "fitted now:" in text
        yield dict(
            rec,
            regions=first["n_regions_at_least"],
            shuffled=first["n_reference_regions"],
            stop=stop[1] if stop else "",
            k=first["k"],
            r=first["r_database"],
            query_residues=first["query_residues"],
            database_residues=first["database_residues"],
            counts=series("n_regions_at_least"),
            reference=series("reference_n_regions_at_least"),
            selected=" ".join(
                str(int(2 * float(a["x"]))) for a in rows if a["in_fit"] == "true"
            ),
        )


if __name__ == "__main__":
    data = sorted(
        [r for directory in map(Path, sys.argv[1:]) for r in collect(directory)],
        key=lambda r: (r["draw"], r["alphabet"]),
    )
    assert len(data) == len({(r["draw"], r["alphabet"]) for r in data})
    with open("tables/stop_counts.csv", "w") as f:
        w = csv.DictWriter(f, data[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(data)
