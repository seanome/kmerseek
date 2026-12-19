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



def load_rows(path):
    with gzip.open(path, "rt") as handle:
        return list(csv.DictReader(handle))


def summarize(raw):
    """Keep absent pairs distinct from pairs with no finite E-value."""
    import math
    metadata = json.loads((DATA / "inputs/metadata.json").read_text())
    expected = [f"bcl.{v}.{a}.{mode}.{mask}.csv.gz"
                for v in ("0.5.0", "0.6.0") for a in ("hp_lehninger2", "gbmr4", "protein20")
                for mode in ("exact", "extended") for mask in ("none", "seg")]
    expected += [f"repeat.{v}.hp_lehninger2.{mode}.{mask}.csv.gz"
                 for v in ("0.5.0", "0.6.0") for mode in ("exact", "extended")
                 for mask in ("none", "seg", "homopolymer")]
    if not (raw / "complete.txt").exists():
        raise ValueError("Search job did not complete")
    assert json.loads((raw / "input-sha256.json").read_text()) == json.loads((DATA / "inputs/sha256.json").read_text())
    for filename, digest in json.loads((DATA / "inputs/sha256.json").read_text()).items():
        assert hashlib.sha256((DATA / "inputs" / filename).read_bytes()).hexdigest() == digest
    pairs, regions, counts = [], [], []
    for name in expected:
        # The version has dots, so parse from the fixed suffix.
        dataset, rest = name.split(".", 1)
        version = rest[:5]
        alphabet, mode, mask, _, _ = rest[6:].split(".")
        log = (raw / name.replace(".csv.gz", ".log")).read_text()
        expected_queries = 26 if dataset == "bcl" else 2
        assert f"Total queries: {expected_queries}\n" in log, name
        rows = load_rows(raw / name)
        grouped = {}
        for r in rows:
            q, t = r["query_name"], r["target_name"]
            if q == t or r["query_md5"] == r["target_md5"]:
                continue
            if dataset == "bcl" and metadata[t]["parent"] == q:
                continue  # A query's own shuffles are not independent negatives.
            kind = metadata[t]["kind"] if dataset == "bcl" else "decoy"
            base = dict(dataset=dataset, version=version, alphabet=alphabet, mode=mode, mask=mask,
                        query=q, target=t, kind=kind)
            value = float(r["region_evalue"]) if r["region_evalue"] else math.inf
            assert not math.isnan(value) and value >= 0
            detail = dict(base, evalue=value,
                          **{k: r[k] for k in ("region_start", "region_end", "target_start", "target_end",
                                              "region_pr_same", "region_run_evalue", "region_ka_evalue")})
            if dataset == "repeat" and ((q.startswith("Q9NZW4") and "TB10B" in t and int(r["region_start"])-int(r["target_start"]) == 342) or
                                        (q.startswith("P15502") and "FMN2" in t and int(r["region_start"])-int(r["target_start"]) == -824)):
                regions.append(detail)
            grouped.setdefault((q, t, kind), []).append(detail)
        for (q, t, kind), values in grouped.items():
            best = min(values, key=lambda r: (r["evalue"], int(r["region_start"]), int(r["target_start"]), int(r["region_end"]), int(r["target_end"])))
            pairs.append(dict(best, regions=len(values)))
        for kind in ("real", "decoy") if dataset == "bcl" else ("decoy",):
            vals = [min(r["evalue"] for r in v) for (q, t, g), v in grouped.items() if g == kind]
            counts.append(dict(dataset=dataset, version=version, alphabet=alphabet, mode=mode, mask=mask,
                               kind=kind, searched_pairs=(625 if kind == "real" else 12500) if dataset == "bcl" else 4,
                               pairs_with_regions=len(vals), finite_evalues=sum(math.isfinite(v) for v in vals),
                               at_1=sum(v <= 1 for v in vals), at_10=sum(v <= 10 for v in vals)))
    for filename, data in [("pairs.tsv.gz", pairs), ("example-regions.tsv.gz", regions), ("counts.tsv", counts)]:
        opener = gzip.open if filename.endswith(".gz") else open
        with opener(DATA / filename, "wt") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(data[0]), delimiter="\t")
            writer.writeheader(); writer.writerows(data)
    print(json.dumps(counts, indent=2))


def measured_masks():
    """Call the repository's unchanged Rust SEG implementation on the fixture sequences."""
    import subprocess
    import tempfile
    records = read_fasta(DATA / "inputs/repeat_queries.fasta") + read_fasta(DATA / "inputs/repeat_targets.fasta")
    source = ROOT / "src/rust/seg.rs"
    # Shallow or tag-less clones lack the release tags, so fetch the two named tags if missing.
    for tag in ("v0.5.0", "v0.6.0"):
        if subprocess.run(["git", "rev-parse", "--verify", "--quiet", f"refs/tags/{tag}"], cwd=ROOT).returncode != 0:
            subprocess.run(["git", "fetch", "--no-tags", "origin", f"refs/tags/{tag}:refs/tags/{tag}"], cwd=ROOT, check=True)
    # Both released tags use this exact implementation, checked before the comparison.
    released = [subprocess.check_output(["git", "show", f"{tag}:src/rust/seg.rs"], cwd=ROOT) for tag in ("v0.5.0", "v0.6.0")]
    assert released[0] == released[1] == source.read_bytes()
    with tempfile.TemporaryDirectory() as tmp:
        driver = Path(tmp) / "masks.rs"
        driver.write_text('#[path = ' + json.dumps(str(source)) + '] mod seg;\n'
                          'use std::io::{self, BufRead};\n'
                          'fn main() { for line in io::stdin().lock().lines() { '
                          'let s=line.unwrap(); let bits:String=seg::seg_mask(s.as_bytes()).iter()'
                          '.map(|m| if *m { \'1\' } else { \'0\' }).collect(); println!("{}",bits); }}')
        binary = Path(tmp) / "masks"
        subprocess.run(["rustc", str(driver), "-o", str(binary)], check=True)
        output = subprocess.check_output([str(binary)], input="".join(seq + "\n" for _, seq in records).encode()).decode().splitlines()
    masks = {name: dict(sequence=seq, mask=bits) for (name, seq), bits in zip(records, output)}
    assert len(output) == len(records) and all(len(v["sequence"]) == len(v["mask"]) for v in masks.values())
    result = dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(), sequences=masks)
    (DATA / "masks.json").write_text(json.dumps(result, indent=2) + "\n")
    return result



def read_table(name):
    opener = gzip.open if name.endswith(".gz") else open
    with opener(DATA / name, "rt") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def plot():
    import math
    import numpy as np
    import pubfig as pf
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    pf.use_style()
    out = ROOT / "docs/images/evalues-0.5.0-0.6.0"
    out.mkdir(parents=True, exist_ok=True)
    pairs, counts = read_table("pairs.tsv.gz"), read_table("counts.tsv")
    colors = {"0.5.0": pf.OKABE_ITO["blue"], "0.6.0": pf.OKABE_ITO["vermillion"]}
    alphabets = [("hp_lehninger2", 15), ("gbmr4", 10), ("protein20", 5)]
    comparisons = []
    for mode in ("exact", "extended"):
        fig, axes = pf.figure(pf.TWO_COLUMN_MM, 120, nrows=2, ncols=3)
        fig.set_layout_engine(None)
        fig.subplots_adjust(top=0.86, bottom=0.1, left=0.09, right=0.98, hspace=0.55, wspace=0.48)
        fig.text(0.5, 0.98, f"Same inputs, masking off | {'exact' if mode == 'exact' else 'index-default'} search | kmerseek 0.5.0 versus 0.6.0", ha="center", va="top")
        fig.text(0.5, 0.945, "One dot = one protein pair with finite E-values in both releases. Below diagonal = smaller E in 0.6.0. Ratio = E(0.6.0) / E(0.5.0).", ha="center", va="top")
        fig.legend(handles=[Line2D([], [], marker="o", ls="", color=pf.OKABE_ITO["bluish_green"], label="Real target"),
                            Line2D([], [], marker="o", ls="", color=pf.OKABE_ITO["reddish_purple"], label="Shuffled target"),
                            Line2D([], [], color="black", ls="--", label="Equal E-values")], loc="upper center", bbox_to_anchor=(0.5, 0.92), ncol=3)
        for i, kind in enumerate(("real", "decoy")):
            for j, (alphabet, k) in enumerate(alphabets):
                ax = axes[i, j]
                selected = [r for r in pairs if r["dataset"] == "bcl" and r["mask"] == "none" and r["mode"] == mode and r["alphabet"] == alphabet and r["kind"] == kind]
                byversion = {v: {(r["query"], r["target"]): float(r["evalue"]) for r in selected if r["version"] == v and math.isfinite(float(r["evalue"]))} for v in colors}
                old, new = byversion.values()
                common = sorted(old.keys() & new.keys())
                x = [math.log10(max(old[key], 1e-300)) for key in common]
                y = [math.log10(max(new[key], 1e-300)) for key in common]
                low = math.floor(min(x + y, default=-1) / 10) * 10
                high = max(2, math.ceil(max(x + y, default=1)))
                ax.plot([low, high], [low, high], "--", color="black", zorder=0)
                ax.scatter(x, y, s=5, alpha=0.45, color=pf.OKABE_ITO["bluish_green" if kind == "real" else "reddish_purple"], edgecolors="none")
                ax.set_xlim(low, high); ax.set_ylim(low, high)
                ax.set_xlabel("log10 E-value, 0.5.0"); ax.set_ylabel("log10 E-value, 0.6.0")
                ax.set_title(f"{alphabet}, k = {k} | {kind}" + ("\n0.5.0 stays exact" if mode == "extended" and alphabet == "protein20" else ""), loc="left")
                onlyold, onlynew = len(old.keys() - new.keys()), len(new.keys() - old.keys())
                ax.text(0.03, 0.97, f"Both: {len(common):,} of {625 if kind == 'real' else 12500:,}\nOnly finite in 0.5.0: {onlyold}\nOnly finite in 0.6.0: {onlynew}\nMedian E ratio: {10**float(np.median(np.array(y)-x)):.2f}", transform=ax.transAxes, va="top", fontsize=5)
                comparisons.append(dict(mode=mode, alphabet=alphabet, kind=kind, both_finite=len(common), only_old_finite=onlyold,
                                        only_new_finite=onlynew, median_log10_ratio=float(np.median(np.array(y)-x)) if common else None,
                                        zero_values=sum(old[key] == 0 or new[key] == 0 for key in common)))
                pf.panel_label(ax, "abcdef"[i*3+j])
        # Legend precedes all marks; all populations and unmatched finite pairs are counted.
        pf.save(fig, out / f"paired_{mode}", formats=("png", "pdf"))
        pf.plt.close(fig)
    (DATA / "paired-summary.json").write_text(json.dumps(comparisons, indent=2) + "\n")
    fig, axes = pf.figure(pf.TWO_COLUMN_MM, 110, nrows=2, ncols=3)
    fig.set_layout_engine(None)
    fig.subplots_adjust(top=0.84, bottom=0.12, left=0.1, right=0.98, hspace=0.6, wspace=0.45)
    fig.text(0.5, 0.98, "Does SEG remove calls? | kmerseek exact search | same 26 queries and 525 targets", ha="center", va="top")
    fig.legend(handles=[Line2D([], [], color=c, marker="o", ls="", label=v) for v,c in colors.items()], loc="upper center", bbox_to_anchor=(0.5, 0.94), ncol=2)
    for i, kind in enumerate(("real", "decoy")):
        for j, (alphabet, k) in enumerate(alphabets):
            ax = axes[i,j]
            for v, offset in (("0.5.0", -0.08), ("0.6.0", 0.08)):
                for x, mask in enumerate(("none", "seg")):
                    r = next(r for r in counts if all(r[key] == value for key,value in dict(dataset="bcl",version=v,alphabet=alphabet,mode="exact",mask=mask,kind=kind).items()))
                    n=int(r["at_10"])
                    ax.plot(x+offset, n, "o", color=colors[v])
                    ax.annotate(str(n), (x+offset,n), xytext=(-5 if offset<0 else 5, 4), textcoords="offset points", ha="right" if offset<0 else "left", fontsize=6)
            ax.set_xticks([0,1], ["Masking off", "SEG on"]); ax.set_xlim(-0.35,1.35)
            ax.set_ylim(0,ax.get_ylim()[1]*1.15)
            ax.set_ylabel(f"{kind.capitalize()} pairs with E ≤ 10\n(of {625 if kind=='real' else 12500:,} searched)")
            ax.set_title(f"{alphabet}, k = {k}",loc="left")
            pf.panel_label(ax,"abcdef"[i*3+j])
    pf.save(fig,out/"seg_calls", formats=("png", "pdf")); pf.plt.close(fig)
    plot_dspp(pf, out, colors)


def plot_dspp(pf, out, colors):
    import math
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    masks = json.loads((DATA/"masks.json").read_text())["sequences"]
    qname, tname = "Q9NZW4__dipeptide_r2", "sp|Q4KMP7|TB10B_HUMAN"
    q,t=masks[qname],masks[tname]
    qs,ts,length,k=1057,715,60,19
    hp=str.maketrans("AFGILMPVWYCDEHKNQRST","hhhhhhhhhhpppppppppp")
    qseq,tseq=q["sequence"][qs:qs+length],t["sequence"][ts:ts+length]
    qe,te=qseq.translate(hp),tseq.translate(hp)
    assert len(qseq)==len(tseq)==length and qe==te
    starts=list(range(length-k+1))
    mono=[len(set(qe[i:i+k]))>1 and len(set(te[i:i+k]))>1 for i in starts]
    seg=["1" not in q["mask"][qs+i:qs+i+k] and "1" not in t["mask"][ts+i:ts+i+k] for i in starts]
    summary=dict(query_start_0based=qs,target_start_0based=ts,length=length,ksize=k,
                 identical_amino_acids=sum(a==b for a,b in zip(qseq,tseq)),identical_classes=sum(a==b for a,b in zip(qe,te)),
                 seeds_without_masking=len(starts),seeds_after_homopolymer=sum(mono),seeds_after_seg=sum(seg),
                 query_masked_residues=q["mask"][qs:qs+length].count("1"),target_masked_residues=t["mask"][ts:ts+length].count("1"))
    (DATA/"dspp-seeds.json").write_text(json.dumps(summary,indent=2)+"\n")
    fig,axes=pf.figure(pf.TWO_COLUMN_MM,125,nrows=3,gridspec_kw={"height_ratios":[1,1.25,1]})
    fig.set_layout_engine(None)
    fig.subplots_adjust(top=0.87,bottom=0.1,left=0.22,right=0.98,hspace=0.7)
    fig.text(0.5,0.99,"DSPP shuffled decoy against TBC1D10B | hp_lehninger2, k = 19 | both releases",ha="center",va="top")
    fig.legend(handles=[Patch(facecolor="#CC79A7",label="Residues masked by SEG"),Patch(facecolor="none",edgecolor="#998051",label="60-position match"),
                        Line2D([],[],marker="o",color="#0072B2",ls="",label="Seed retained"),Line2D([],[],marker="x",color="#999999",ls="",label="Seed removed")],loc="upper center",bbox_to_anchor=(0.5,0.955),ncol=2)
    ax=axes[0]
    for y,(name,seq,start) in enumerate((("DSPP decoy",q,qs),("TBC1D10B",t,ts))):
        ax.plot([1,len(seq["sequence"])],[y,y],color="black",zorder=0)
        bits=seq["mask"]+"0";begin=None
        for i,bit in enumerate(bits):
            if bit=="1" and begin is None: begin=i
            if bit=="0" and begin is not None:
                ax.add_patch(Rectangle((begin+1,y-0.13),i-begin,0.26,facecolor="#CC79A7",edgecolor="none"));begin=None
        ax.add_patch(Rectangle((start+1,y-0.25),length,0.5,facecolor="none",edgecolor="#998051"))
        ax.text(start+1,y+0.32,f"{start+1}–{start+length}",ha="left",fontsize=6)
    ax.set_yticks([0,1],["DSPP decoy","TBC1D10B"]);ax.set_ylim(1.65,-0.55)
    ax.set_xlim(1,len(q["sequence"]));ax.set_xlabel("Position in the original protein (1-based)")
    ax=axes[1];ax.axis("off")
    rows=[("DSPP",qseq),("HP classes",qe),("same class","".join("|" if a==b else " " for a,b in zip(qe,te))),("HP classes",te),("TBC1D10B",tseq)]
    for i,(label,seq) in enumerate(rows):
        ax.text(-0.01,1-i*0.19,label,ha="right",va="center",transform=ax.transAxes,fontsize=6)
        ax.text(0.015,1-i*0.19,seq,ha="left",va="center",transform=ax.transAxes,family="monospace",fontsize=6)
    ax.text(0,-0.1,f"{summary['identical_amino_acids']}/60 identical amino acids; 60/60 same HP class. SEG masks {summary['query_masked_residues']}/60 query and {summary['target_masked_residues']}/60 target residues.\nh = AFGILMPVWY; p = CDEHKNQRST. SEG uses amino-acid composition, not HP-class composition.",transform=ax.transAxes,va="top",fontsize=6)
    ax=axes[2]
    for y,(label,keep) in enumerate((("Masking off",[True]*len(starts)),("Homopolymer filter",mono),("SEG",seg))):
        for i,retained in enumerate(keep):
            ax.plot(qs+i+1,y,"o" if retained else "x",color="#0072B2" if retained else "#999999",markersize=2.5)
        ax.text(qs+len(starts)+4,y,f"{sum(keep)}/{len(starts)} retained",va="center",fontsize=6)
    ax.set_yticks([0,1,2],["Masking off","Homopolymer filter","SEG"]);ax.set_ylim(2.5,-0.5)
    ax.set_xlim(qs-1,qs+len(starts)+19);ax.set_xlabel("Start position of each shared 19-residue seed in the DSPP decoy")
    for ax,letter in zip(axes,"abc"):pf.panel_label(ax,letter)
    pf.save(fig,out/"dspp_masking", formats=("png", "pdf"));pf.plt.close(fig)
    # E-values belong to matched regions; a missing region gets its own nonnumeric column.
    rows=read_table("example-regions.tsv.gz")
    exact_region=[r for r in rows if r["dataset"]=="repeat" and r["query"]==qname and r["target"]==tname and int(r["region_start"])==qs and int(r["target_start"])==ts and int(r["region_end"])==qs+length and int(r["target_end"])==ts+length]
    table=[]
    fig,axes=pf.figure(pf.TWO_COLUMN_MM,65,ncols=2)
    fig.set_layout_engine(None)
    fig.subplots_adjust(top=0.72,bottom=0.23,left=0.14,right=0.98,wspace=0.45)
    fig.text(0.5,0.99,"The same 60-position DSPP match | two-target database (TBC1D10B and FMN2)",ha="center",va="top")
    fig.legend(handles=[Line2D([],[],color=c,marker="o",ls="",label=v) for v,c in colors.items()]+[Line2D([],[],color="black",marker="x",ls="",label="60-position region absent")],loc="upper center",bbox_to_anchor=(0.5,0.94),ncol=3)
    for ax,mode,letter in zip(axes,("exact","extended"),"ab"):
        for y,mask in enumerate(("none","homopolymer","seg")):
            for version,offset in (("0.5.0",-0.1),("0.6.0",0.1)):
                found=[r for r in exact_region if r["version"]==version and r["mode"]==mode and r["mask"]==mask]
                assert len(found)<=1
                e=float(found[0]["evalue"]) if found else None
                table.append(dict(version=version,mode=mode,mask=mask,evalue=e,region_present=bool(found)))
                x=math.log10(e) if e is not None and e>0 else 1.5
                ax.plot(x,y+offset,"o" if e is not None else "x",color=colors[version])
                if e is not None: ax.annotate(f"{e:.2g}",(x,y+offset),xytext=(4,-7 if offset>0 else 4),textcoords="offset points",fontsize=6)
        ax.set_xlim(-5,2.5);ax.set_xticks([-5,-4,-3,-2,-1,1.5],["-5","-4","-3","-2","-1","full region\nabsent"])
        ax.set_yticks([0,1,2],["Masking off","Homopolymer filter","SEG"]);ax.set_ylim(2.5,-0.5)
        ax.set_xlabel("log10 E-value (smaller = more significant)");ax.set_title(mode.capitalize(),loc="left");pf.panel_label(ax,letter)
    (DATA/"dspp-evalues.json").write_text(json.dumps(table,indent=2)+"\n")
    pf.save(fig,out/"dspp_evalues", formats=("png", "pdf"));pf.plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=["prepare", "summarize", "masks", "plot"])
    parser.add_argument("--raw", type=Path, default=DATA / "raw")
    args = parser.parse_args()
    if args.command == "prepare": prepare()
    elif args.command == "masks": measured_masks()
    elif args.command == "plot": plot()
    else: summarize(args.raw)
