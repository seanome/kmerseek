"""Checks for the release image test scripts; no kmerseek search runs here.

Every check in check_release_image.py has a case below that breaks only that check and
expects its own message, and every limit (the E <= 10 cutoff, the 1e-9 tolerance) has a
case just past it, so deleting or loosening a check fails a test. The shell script runs
end to end against a stand-in for apptainer that copies prepared outputs and logs every
call, which is compared with the calls the real run must make.
"""

import ast
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import textwrap

import pytest

SCRIPTS = Path(__file__).parent
REPO = SCRIPTS.parent
FIXTURE = SCRIPTS / "testdata/ced9_vs_bcl2_25.hp.k12.search.csv"
TARGETS = REPO / "tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz"
CED9 = REPO / "tests/testdata/fasta/ced9.fasta"
VERSION = "0.6.1"
COMMIT = "84cda781b2d3db4ad26f0b317b39bc07ed7b461f"  # git rev-parse v0.6.1^{commit}
OTHER_COMMIT = "7adb89aa9c011fbe3d2e28b052d59ab53cc590d2"  # git rev-parse v0.6.0^{commit}
DIGEST = "docker://olgabot/kmerseek@sha256:" + "5ec2c638d15d80e4b3ccee99e684eeaa2c64420f3b719615923190c4b04a66cb"
PARSER_ERROR = "error: invalid value '0' for '--max-evalue <MAX_EVALUE>': `0` must be above 0"
BCLXL = "sp|Q07817|B2CL1_HUMAN Bcl-2-like protein 1 OS=Homo sapiens OX=9606 GN=BCL2L1 PE=1 SV=1"
BOK = "sp|Q9UMX3|BOK_HUMAN Bcl-2-related ovarian killer protein OS=Homo sapiens OX=9606 GN=BOK PE=1 SV=1"
# docs/validation/0.6.1/image/pairs.tsv: pairs at E <= 10, pairs with no cutoff, their rows.
PAIR_COUNTS = {"hp_lehninger2": (12, 217, 590, 4605, 9828), "gbmr4": (10, 210, 572, 3002, 8338),
               "protein20": (5, 32, 32, 66, 66)}
TIMEOUT = 120  # seconds; a stand-in that loops fails the test instead of hanging it


def read_rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle))


def write_rows(path, rows, fieldnames=None):
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def chain_rows(fixture):
    """113 real fixture rows laid out as the chained search's 14 pairs.

    Only the layout is the chained search's (pairs, region counts, the BCL-xL/BOK
    E-value); the rows are CED-9 regions, enough to exercise the validator.
    """
    rows = [dict(r) for r in fixture[:113]]
    names = {0: (BCLXL, BOK), 1: (BOK, BCLXL)}  # the real output has both directions
    for i, r in enumerate(rows):
        pair = i % 14
        r["query_name"], r["target_name"] = names.get(pair, (f"query{pair}", f"target{pair}"))
        r["region_n_chained"] = "1"
    rows[0]["region_evalue"] = "0.00047047162957594474"
    rows[1]["region_evalue"] = "0.00042815"  # BOK against BCL-xL, as in job 56890245
    rows[2]["region_n_chained"] = "2"
    return rows


def alphabet_rows(template, alphabet, ksize, kept_pairs, pairs, kept_rows, rows):
    """Rows with 0.6.1's pair and row counts, from one fixture row.

    Each pair has its own target. Kept pairs have lowest E-value 1, except one at exactly
    10; the others have 50, except one at 10.5, so moving the cutoff either way fails.
    """
    out = []
    for pair in range(pairs):
        kept = pair < kept_pairs
        share, extra = divmod(kept_rows if kept else rows - kept_rows, kept_pairs if kept else pairs - kept_pairs)
        n = share + (pair % (kept_pairs if kept else pairs - kept_pairs) < extra)
        lowest = ("10" if pair == 0 else "1") if kept else ("10.5" if pair == kept_pairs else "50")
        for i in range(n):
            out.append({**template, "moltype": alphabet, "ksize": str(ksize), "scaled": "1",
                        "query_md5": "q" * 32, "target_md5": f"{pair:032d}",
                        "query_name": "query", "target_name": f"target{pair}",
                        "region_start": str(i), "region_evalue": lowest if i == 0 else "50"})
    return out


def make_results(root):
    """A results folder that passes: the committed CED-9 fixture, 0.6.1's counts."""
    fixture = read_rows(FIXTURE)
    (root / "scripts/testdata").mkdir(parents=True)
    (root / "scripts/testdata" / FIXTURE.name).write_bytes(FIXTURE.read_bytes())
    (root / "fixture.csv").write_bytes(FIXTURE.read_bytes())
    for alphabet, (ksize, kept_pairs, pairs, kept_rows, rows) in PAIR_COUNTS.items():
        uncapped = alphabet_rows(fixture[0], alphabet, ksize, kept_pairs, pairs, kept_rows, rows)
        write_rows(root / f"{alphabet}.all.csv", uncapped)
        write_rows(root / f"{alphabet}.default.csv", [r for r in uncapped if int(r["target_md5"]) < kept_pairs])
    write_rows(root / "chain.csv", chain_rows(fixture))


def edit(path, change):
    rows = read_rows(path)
    fieldnames = list(rows[0])
    replaced = change(rows)
    rows = rows if replaced is None else replaced
    write_rows(path, rows, fieldnames=list(rows[0]) if rows else fieldnames)


def set_all(column, value):
    def change(rows):
        for r in rows:
            r[column] = value
    return change


def rename_pair(target, query_name, target_name):
    def change(rows):
        for r in rows:
            if r["target_name"] == target:
                r.update(query_name=query_name, target_name=target_name)
    return change


def run_validator(*args):
    return subprocess.run([sys.executable, "-I", str(SCRIPTS / "check_release_image.py"), *args],
                          capture_output=True, text=True, timeout=TIMEOUT)


def scale(column, factor, row=0):
    def change(rows):
        rows[row][column] = repr(float(rows[row][column]) * factor)
    return change


def add_pair(evalue):
    def change(rows):
        rows.append({**rows[0], "target_md5": "f" * 32, "target_name": "new", "region_evalue": evalue})
    return change


P20_ALL, P20_KEPT = "protein20.all.csv", "protein20.default.csv"
# (file, change, the start of the message that must explain the failure)
BROKEN_RESULTS = {
    "kept coordinate": (P20_KEPT, lambda r: r[0].update(region_start="999999"), "protein20: default rows differ"),
    "kept E-value": (P20_KEPT, lambda r: r[0].update(region_evalue="999999"), "protein20: default rows differ"),
    "kept pair dropped": (P20_KEPT, lambda r: [x for x in r if x["target_md5"] != r[0]["target_md5"]],
                          "protein20: default output keeps 31 pairs, the uncapped output has 32 with E <= 10; "
                          "kept but not expected: none; expected but not kept: query -> target0"),
    "pair over the cutoff kept": ("hp_lehninger2.default.csv",
                                  lambda r: r.append({**r[0], "target_md5": f"{217:032d}", "target_name": "target217"}),
                                  "hp_lehninger2: default output keeps 218 pairs"),
    "uncapped pair added": (P20_ALL, add_pair("50"), "protein20: pairs (default, no cutoff) and rows"),
    "pair added at E <= 10 to both": ("gbmr4.all.csv", add_pair("1"), "gbmr4: default output keeps 210"),
    "uncapped row twice": (P20_ALL, lambda r: r.append(dict(r[0])), "protein20 uncapped output has 1 rows"),
    "kept row twice": (P20_KEPT, lambda r: r.append(dict(r[0])), "protein20 default output has 1 rows"),
    "wrong alphabet": (P20_ALL, set_all("moltype", "hp_lehninger2"), "protein20: rows report"),
    "wrong k": (P20_KEPT, set_all("ksize", "12"), "protein20: rows report"),
    "wrong scaled": (P20_KEPT, set_all("scaled", "2"), "protein20: rows report"),
    "pr_same_from": (P20_ALL, set_all("pr_same_from", "pair"), "protein20: pr_same_from is"),
    "removed column back": (P20_ALL, set_all("region_poisson_score", "1"), "protein20: removed columns"),
    "self match": (P20_ALL, lambda r: r[0].update(target_md5=r[0]["query_md5"]), "protein20: a protein was reported"),
    "empty default": (P20_KEPT, lambda r: [], "protein20: a search wrote no rows"),
    "fixture coordinate": ("fixture.csv", lambda r: r[0].update(target_end="999999"), "CED-9 row"),
    "fixture E-value": ("fixture.csv", lambda r: r[0].update(region_evalue="123456"), "CED-9 row"),
    "fixture number off by 1e-8": ("fixture.csv", scale("query_enrichment", 1 + 1e-8), "CED-9 row"),
    "fixture whole number as decimal": ("fixture.csv", lambda r: r[0].update(region_start=r[0]["region_start"] + ".0"),
                                        "CED-9 row"),
    "fixture other E-value": ("fixture.csv", lambda r: r[0].update(region_ka_evalue="123456"), "CED-9 row"),
    "fixture sequence": ("fixture.csv", lambda r: r[0].update(region_subseq="WWWW"), "CED-9 row"),
    "fixture source": ("fixture.csv", set_all("region_evalue_source", "ka"), "CED-9 row"),
    "fixture empty": ("fixture.csv", lambda r: [], "the CED-9 search wrote no rows"),
    "fixture extra column": ("fixture.csv", set_all("extra", "1"), "CED-9 output columns differ"),
    "fixture row dropped": ("fixture.csv", lambda r: r[1:], "CED-9 output has 330 rows"),
    "fixture row twice": ("fixture.csv", lambda r: r.append(dict(r[0])), "CED-9 output has 1 rows"),
    "chain E-value": ("chain.csv", lambda r: r[0].update(region_evalue="0.00128"), "BCL-xL against BOK has E"),
    "chain E-value off by 1e-8": ("chain.csv", scale("region_evalue", 1 + 1e-8), "BCL-xL against BOK has E"),
    "chain row twice": ("chain.csv", lambda r: r.append(dict(r[3])), "chained output has 1 rows"),
    "chain pair dropped": ("chain.csv", lambda r: [x for x in r if x["target_name"] != BOK],
                           "chained output rows by region count"),
    "chain BCL-xL/BOK renamed": ("chain.csv", rename_pair(BOK, "query0", "target0"),
                                 "chained output has no BCL-xL"),
    "chain pairs merged": ("chain.csv", rename_pair("target13", "query12", "target12"),
                           "chained output has 13 pairs"),
    "chain not made": ("chain.csv", lambda r: r[2].update(region_n_chained="1"), "chained output rows by region"),
}


def test_results_pass_and_write_pairs(tmp_path):
    make_results(tmp_path)
    result = run_validator("results", str(tmp_path))
    assert result.returncode == 0, result.stderr
    assert "all 331 fixture rows (25 targets) match in every column" in result.stdout
    assert "BCL-xL against BOK kept at E = 0.00047" in result.stdout
    committed = REPO / "docs/validation/0.6.1/image/pairs.tsv"
    assert (tmp_path / "pairs.tsv").read_text() == committed.read_text()


def test_results_allow_last_bit_differences(tmp_path):
    # The image's CED-9 output differs from the fixture in the last bits of two columns
    # (Linux against macOS sums); 5.7e-16 relative is within the tolerance of 1e-9.
    make_results(tmp_path)
    edit(tmp_path / "fixture.csv", lambda r: r[0].update(
        query_enrichment=repr(float(r[0]["query_enrichment"]) * (1 + 6e-16))))
    assert run_validator("results", str(tmp_path)).returncode == 0


@pytest.mark.parametrize("name", list(BROKEN_RESULTS))
def test_results_reject_each_broken_output(tmp_path, name):
    path, change, message = BROKEN_RESULTS[name]
    make_results(tmp_path)
    edit(tmp_path / path, change)
    result = run_validator("results", str(tmp_path))
    assert result.returncode == 1, (name, result.stdout)
    assert result.stderr.startswith("FAILED: " + message), (name, result.stderr)
    assert result.stdout == "", "nothing is reported as correct when a check fails"


def test_results_cannot_be_switched_off_by_optimize(tmp_path):
    make_results(tmp_path)
    edit(tmp_path / "chain.csv", BROKEN_RESULTS["chain E-value"][1])
    for flags, env in (["-OO"], {}), ([], {"PYTHONOPTIMIZE": "2"}):
        result = subprocess.run([sys.executable, *flags, str(SCRIPTS / "check_release_image.py"), "results",
                                 str(tmp_path)], capture_output=True, text=True, timeout=TIMEOUT,
                                env={**os.environ, **env})
        assert result.returncode == 1, (flags, env)


def test_results_reject_a_repeated_column(tmp_path):
    # csv.DictReader keeps one value per column name, so a repeated name must be refused.
    make_results(tmp_path)
    fixture = list(csv.reader(FIXTURE.open()))
    column = fixture[0].index("region_evalue")
    with (tmp_path / "fixture.csv").open("w") as handle:
        csv.writer(handle).writerows([row[:column] + ["999"] + row[column + 1:] + [row[column]] if i else
                                      row + ["region_evalue"] for i, row in enumerate(fixture)])
    result = run_validator("results", str(tmp_path))
    assert result.returncode == 1 and result.stderr.startswith(
        "FAILED: fixture.csv repeats the column(s) ['region_evalue']"), result.stderr


def test_validator_needs_only_the_standard_library():
    # Sherlock runs it with the python/3.12.1 module, which has no polars or numpy.
    tree = ast.parse((SCRIPTS / "check_release_image.py").read_text())
    imported = {a.name.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    imported |= {n.module.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)}
    assert imported <= set(sys.stdlib_module_names), imported - set(sys.stdlib_module_names)


def write_labels(root, version=VERSION, commit=COMMIT, printed=VERSION):
    labels = {"org.opencontainers.image.version": version, "org.opencontainers.image.revision": commit}
    (root / "image-metadata.json").write_text(json.dumps({"data": {"attributes": {"labels": labels}}}))
    (root / "version.txt").write_text(f"kmerseek {printed}\n")


@pytest.mark.parametrize("labels,expected,message", [
    ({}, (VERSION, COMMIT), None),
    ({"version": "0.6.0"}, (VERSION, COMMIT), "image version label is '0.6.0'"),
    ({"commit": OTHER_COMMIT}, (VERSION, COMMIT), "image revision label"),
    ({"printed": "0.6.0"}, (VERSION, COMMIT), "the image's binary prints 'kmerseek 0.6.0'"),
    ({}, ("v0.6.1", COMMIT), "version 'v0.6.1' is not of the form"),
    ({}, (VERSION, COMMIT[:7]), "commit '84cda78' is not 40"),
])
def test_labels(tmp_path, labels, expected, message):
    write_labels(tmp_path, **labels)
    result = run_validator("labels", str(tmp_path / "image-metadata.json"), str(tmp_path / "version.txt"),
                           *expected)
    if message is None:
        assert result.returncode == 0, result.stderr
    else:
        assert result.returncode == 1 and result.stderr.startswith("FAILED: " + message), result.stderr


def make_inputs(path, commit=COMMIT, mode="w:gz"):
    """inputs.tar.gz as `git archive --format=tar.gz <commit> <paths>` makes it."""
    with tarfile.open(path, mode, format=tarfile.PAX_FORMAT,
                      pax_headers={"comment": commit} if commit else {}) as tar:
        for source, name in ((TARGETS, "tests/testdata/fasta/" + TARGETS.name),
                             (CED9, "tests/testdata/fasta/ced9.fasta"),
                             (FIXTURE, "scripts/testdata/" + FIXTURE.name)):
            tar.add(source, arcname=name)


@pytest.mark.parametrize("archive,expected,message", [
    ({}, (VERSION, COMMIT), None),
    ({"commit": OTHER_COMMIT}, (VERSION, COMMIT), f"inputs.tar.gz was made from commit {OTHER_COMMIT}"),
    ({"commit": None}, (VERSION, COMMIT), "inputs.tar.gz was made from commit None"),
    ({"mode": "w"}, (VERSION, COMMIT), "inputs.tar.gz is not a gzip tar archive"),
    ({}, ("v0.6.1", COMMIT), "version 'v0.6.1' is not of the form"),
    ({}, (VERSION, COMMIT[:7]), "commit '84cda78' is not 40"),
])
def test_preflight_ties_inputs_to_commit(tmp_path, archive, expected, message):
    make_inputs(tmp_path / "inputs.tar.gz", **archive)
    result = run_validator("preflight", str(tmp_path / "inputs.tar.gz"), *expected)
    if message is None:
        assert result.returncode == 0, result.stderr
    else:
        assert result.returncode == 1 and message in result.stderr, result.stderr


APPTAINER = r"""#!/bin/bash
echo "$*" >> "$STUB/calls.txt"
case "$1" in
pull) : > "$2" ;;
inspect) cat "$STUB/image-metadata.json" ;;
exec)
    while (( $# )) && [[ "$1" != /usr/local/bin/kmerseek ]]; do
        [[ "$1" == --bind ]] && { work=${2%%:*}; shift; }
        shift
    done
    (( $# )) || { echo "stand-in: no /usr/local/bin/kmerseek in the call" >&2; exit 99; }
    shift
    cd "$work"
    if [[ "$1" == --version ]]; then cat "$STUB/version.txt"; exit; fi
    if [[ " $* " == *" --help "* ]]; then echo help; exit; fi
    if [[ " $* " == *" --max-evalue 0 "* ]]; then echo "$PARSER_ERROR" >&2; exit 2; fi
    prev=; for a in "$@"; do [[ "$prev" == --output ]] && out=$a; prev=$a; done
    if [[ "$1" == index ]]; then mkdir "$out"; else cp "$STUB/$out" "$out"; fi ;;
esac
"""


def run_shell(tmp_path, image=DIGEST, version=VERSION, commit=COMMIT, printed=VERSION, inputs=True,
              before=None):
    stub, bin_dir, folder, scratch = (tmp_path / d for d in ("stub", "bin", "in", "scratch"))
    for d in (stub, bin_dir, folder, scratch):
        d.mkdir()
    make_results(stub)
    write_labels(stub, printed=printed)
    if before:
        before(stub)
    (bin_dir / "apptainer").write_text(APPTAINER)
    (bin_dir / "module").write_text("#!/bin/bash\n")
    for tool in ("apptainer", "module"):
        (bin_dir / tool).chmod(0o755)
    (bin_dir / "python3").symlink_to(sys.executable)
    if inputs:
        make_inputs(folder / "inputs.tar.gz")
        (folder / "check_release_image.py").write_bytes((SCRIPTS / "check_release_image.py").read_bytes())
    env = {**clean_environ(), "PATH": f"{bin_dir}:{os.environ['PATH']}", "STUB": str(stub),
           "PARSER_ERROR": PARSER_ERROR, "SLURM_JOB_ID": "4242", "L_SCRATCH_JOB": str(scratch)}
    env.pop("SLURM_CPUS_PER_TASK", None)
    result = subprocess.run([str(SCRIPTS / "check_release_image.sh"), str(folder), image, version, commit],
                            capture_output=True, text=True, env=env, timeout=TIMEOUT)
    return result, folder / "result_4242", stub


def clean_environ():
    """The environment without exported shell functions, such as Lmod's `module`."""
    return {k: v for k, v in os.environ.items() if not k.startswith("BASH_FUNC_") and k != "BASH_ENV"}


def expected_calls():
    """Every apptainer call the real run makes, in order; $JOB is the job's scratch folder."""
    ks = "exec --cleanenv --bind $JOB:/work --pwd /work $JOB/kmerseek.sif /usr/local/bin/kmerseek "
    targets = "tests/testdata/fasta/" + TARGETS.name
    query = "tests/testdata/fasta/ced9.fasta"
    calls = [f"pull $JOB/kmerseek.sif {DIGEST}", "inspect --json $JOB/kmerseek.sif",
             ks + "--version", ks + "search --help", ks + "index --help"]
    for alphabet, (k, *_) in PAIR_COUNTS.items():
        same = f"--alphabet {alphabet} --ksize {k}"
        calls += [ks + f"index --input {targets} --output {alphabet}.db {same}",
                  ks + f"search --query {targets} --target {alphabet}.db {same} --output {alphabet}.default.csv",
                  ks + f"search --query {targets} --target {alphabet}.db {same} --max-evalue inf "
                       f"--output {alphabet}.all.csv"]
    calls += [ks + f"search --query {query} --target hp_lehninger2.db --alphabet hp_lehninger2 --ksize 12 "
                   "--min-shared-kmers 0 --extend-mismatch-penalty 0 --max-evalue inf --output fixture.csv",
              ks + f"index --input {targets} --output hp.db --alphabet hp --ksize 12 --ka-queries 0",
              ks + f"search --query {targets} --target hp.db --alphabet hp --ksize 12 --max-evalue 1e-3 "
                   "--extend-mismatch-penalty 2 --ka-k 0.03 --pr-same-from pair --chain-max-gap 100 "
                   "--chain-max-shift 50 --output chain.csv",
              ks + f"search --query {query} --target hp_lehninger2.db --max-evalue 0"]
    return calls


def test_shell_runs_end_to_end_without_cpus_per_task(tmp_path):
    result, out, stub = run_shell(tmp_path)
    log = result.stdout + result.stderr
    assert result.returncode == 0, log
    assert "RELEASE IMAGE CHECK PASSED" in log
    assert (out / "pairs.tsv").exists() and (out / "chain.csv").exists()
    summary = (out / "summary.txt").read_text()
    assert "chained search: 14 pairs" in summary
    assert (out / "check.log").read_text().endswith("RELEASE IMAGE CHECK PASSED\n")
    provenance = (out / "provenance.txt").read_text()
    for line in (f"expected_source_commit={COMMIT}", "  check_release_image.sh (run as ",
                 "check_release_image.py", f"preflight: inputs archive made from {COMMIT}"):
        assert line in provenance, line
    calls = re.sub(r"\S*/kmerseek-release-check\.\w+", "$JOB", (stub / "calls.txt").read_text())
    assert calls.splitlines() == expected_calls()


def test_shell_keeps_finished_outputs_when_a_search_fails(tmp_path):
    # Node-local scratch is deleted when the job ends, so finished outputs are copied out.
    result, out, _ = run_shell(tmp_path, before=lambda stub: (stub / "chain.csv").unlink())
    assert result.returncode != 0
    assert (out / "protein20.all.csv").exists() and (out / "fixture.csv").exists()
    assert not (out / "summary.txt").exists()


def test_shell_stops_when_binary_reports_another_version(tmp_path):
    result, out, _ = run_shell(tmp_path, printed="0.6.0")
    assert result.returncode == 1
    assert "the image's binary prints 'kmerseek 0.6.0'" in result.stdout + result.stderr
    assert not (out / "summary.txt").exists() or (out / "summary.txt").read_text() == ""


@pytest.mark.parametrize("args,message", [
    ({"image": "docker://olgabot/kmerseek:0.6.1"}, "immutable Docker digest"),
    ({"version": "v0.6.1"}, "Version 'v0.6.1' is not of the form"),
    ({"commit": "84cda78"}, "Commit '84cda78' is not 40"),
    ({"commit": OTHER_COMMIT}, f"was made from commit {COMMIT}, expected {OTHER_COMMIT}"),
    ({"inputs": False}, "Missing"),
])
def test_shell_rejects_bad_arguments_before_pulling(tmp_path, args, message):
    result, out, stub = run_shell(tmp_path, **args)
    assert result.returncode == 1
    assert message in result.stderr, result.stderr
    assert not (stub / "calls.txt").exists(), "no image command ran"


def test_shell_refuses_to_overwrite_a_result_folder(tmp_path):
    (tmp_path / "in").mkdir()
    (tmp_path / "in/result_4242").mkdir()
    for d in ("stub", "bin", "scratch"):
        (tmp_path / d).mkdir()
    env = {**clean_environ(), "SLURM_JOB_ID": "4242", "L_SCRATCH_JOB": str(tmp_path / "scratch")}
    make_inputs(tmp_path / "in/inputs.tar.gz")
    (tmp_path / "in/check_release_image.py").write_text("")
    result = subprocess.run([str(SCRIPTS / "check_release_image.sh"), str(tmp_path / "in"), DIGEST, VERSION, COMMIT],
                            capture_output=True, text=True, env=env, timeout=TIMEOUT)
    assert result.returncode == 1 and "already exists" in result.stderr


@pytest.mark.parametrize("status,message,passes", [
    (2, PARSER_ERROR, True),
    (1, PARSER_ERROR, False),
    (137, "FATAL: container runtime failed", False),
    (2, "FATAL: container runtime failed", False),
    (0, PARSER_ERROR, False),
    (2, "error: unexpected argument '--max-evalue' found", False),
    (2, "error: invalid value '0' for '--min-shared-kmers <N>': `0` must be above 0", False),
])
def test_invalid_cutoff_guard_requires_parser_error(tmp_path, status, message, passes):
    script = (SCRIPTS / "check_release_image.sh").read_text()
    guard = script.split("# Invalid cutoffs must fail before any search runs.\n", 1)[1]
    guard = textwrap.dedent(guard.split("\n    fi\n", 1)[0] + "\n    fi\n")
    # The stand-in answers only the zero cutoff the guard must send, and on stderr.
    stub = ('ks() { [[ " $* " == *" --max-evalue 0 "* ]] || return 99; '
            'printf "%s\\n" "$FAKE_MESSAGE" >&2; return "$FAKE_STATUS"; }\n')
    result = subprocess.run(["bash", "-ue", "-c", stub + guard],
                            env={**clean_environ(), "OUT": str(tmp_path), "QUERY": "unused",
                                 "FAKE_STATUS": str(status), "FAKE_MESSAGE": message},
                            capture_output=True, text=True, timeout=TIMEOUT)
    assert (result.returncode == 0) == passes, result.stdout + result.stderr
