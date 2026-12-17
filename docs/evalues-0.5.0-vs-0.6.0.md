# E-values and masking: kmerseek 0.5.0 versus 0.6.0

Both released images searched identical inputs. In exact searches, 0.6.0 generally gives smaller E-values to both real-protein pairs and shuffled controls. SEG masking removes matching seeds in both versions; it is a separate operation from calculating an E-value.

## What happens to the DSPP decoy?

![DSPP residues and retained seeds](images/evalues-0.5.0-0.6.0/dspp_masking.png)

The DSPP shuffled decoy and TBC1D10B share only **2 identical amino acids in 60 positions**, but all 60 positions agree after hydrophobic/polar encoding. The middle becomes a long run of the polar class. A **seed** is a matching k-mer from which a region can start; here k is 19.

- Masking off: all **42** possible 19-residue starts in this region remain.
- `--remove-low-complexity`: removes k-mers that encode to one repeated symbol. The three starts containing the hydrophobic residues at the edges remain. Exact matching leaves shorter pieces. Extension can grow those pieces back into the full 60-position region.
- `--seg-mask`: detects repetitive stretches from the original amino acids. It masks 60 of the 60 query residues and 59 of the 60 target residues. Every possible seed touches a masked residue, so **none of the 42 starts remain**.

Both options default to off in both releases. Neither changes the input FASTA. SEG filters seeds before extension; it is not a hard barrier that extension can never cross. The SEG implementation is identical in the two release tags. It uses 12-residue windows, an entropy threshold of 2.2 bits to start a segment and 2.5 bits to extend it. Entropy measures how varied the amino acids in the window are. This implementation omits the final segment-trimming step of NCBI SEG.

![The same DSPP region with each filter](images/evalues-0.5.0-0.6.0/dspp_evalues.png)

For this same 60-position region, `region_evalue` changes from **0.00166263 to 0.000724982** with masking off. After the homopolymer filter, extension recovers that region and those same E-values. With SEG, the region is absent: the cross does **not** mean a zero or infinite E-value. In the exact-search homopolymer arm, shorter matching pieces still exist; the cross means the full 60-position region is absent.

These values are measured against **two target proteins**, TBC1D10B and FMN2, totaling 2,530 residues. They are not the human-proteome E-values in the earlier DSPP figure. Database size is part of the E-value calculation. This small example demonstrates the masking mechanism, not calibration against a full proteome. The extended example uses fixed mismatch penalty 2, give-up margin 8, K 0.0008 and r_database 0.738, borrowed from the existing notebook-344 fixture; these constants were not fitted to this two-protein database. This DSPP region has no Karlin–Altschul E-value and uses the run-based fallback in both releases.

## E-values on identical real and shuffled inputs

![Paired exact-search E-values](images/evalues-0.5.0-0.6.0/paired_exact.png)

Each dot compares the lowest `region_evalue` for the same query–target pair. The region providing that minimum can differ between releases; its coordinates are retained in the pair table. Both axes show log10 E-value: 0 means E = 1, −3 means E = 0.001. Dots below the diagonal have smaller E-values in 0.6.0. The median ratios for real targets are **0.72, 0.61 and 0.25**, respectively, for hp_lehninger2, gbmr4 and protein20. For shuffled targets they are **0.72, 0.62 and 0.26**. Every dot is shown; these are descriptions of this fixture, not confidence intervals or independent biological replicates.

The query set contains the 25 BCL-2-like fixture proteins plus CED-9. The target set contains those 25 real proteins and 500 dipeptide-preserving shuffles, 20 per protein. Identical-sequence self comparisons and each query's own shuffles are excluded from the analysis. This leaves **625 real-target pairs and 12,500 shuffled-target pairs**. Every search processed all 26 queries. A pair with no reported region is counted in the denominator but has no E-value to plot. All plotted pairs have finite E-values in both releases; the missing-pair counts are in the [count table](validation/evalues-0.5.0-0.6.0/counts.tsv).

The exact searches disable extension and keep each version's composition rule: `region` in 0.5.0 and `region-length-scaled` in 0.6.0. Version 0.6.0 also multiplies the run E-value by its discrete-length correction. Thus this panel measures the combined released behavior, not one formula change in isolation. Smaller E-values affect real proteins and decoys alike; they do not by themselves establish better calibration or ranking.

![Paired searches following each index's fit](images/evalues-0.5.0-0.6.0/paired_extended.png)

This second comparison follows each newly built index's default fit and extension behavior. For **protein20, 0.5.0 stays exact**: its scoring/extension bug prevents an index fit. Version 0.6.0 extends those regions. That bug was fixed in 0.5.1; it is part of the requested 0.5.0-to-0.6.0 comparison. The 0.6.0 protein20 fit warned that only seven score bins supported it. The hp_lehninger2 and gbmr4 runs use fits estimated separately by each release on identical target sequences.

## What masking costs on the real proteins

![Pairs passing E at most 10 with SEG off and on](images/evalues-0.5.0-0.6.0/seg_calls.png)

At E ≤ 10 in the exact-search 0.6.0 runs, SEG changes the real-target pair counts from **15 to 10**, **40 to 33**, and **36 to 34**. The corresponding shuffled-target counts change from **157 to 107**, **210 to 160**, and **203 to 149**. The alphabet order is hp_lehninger2 k=15, gbmr4 k=10, and protein20 k=5. Masking removes chance matches, but it can also remove matches involving real proteins. These real-target pairs are not a curated truth set for measuring sensitivity.

## Reproduce and inspect

The [runner](../scripts/run_release_evalue_comparison.sh) records the immutable release-image digests and runs 36 searches on Sherlock. Separate indexes are built for each release. Both use scaled=1. To compare E-values without different reporting cutoffs hiding pairs, 0.5.0 uses `--max-query-pvalue 1 --min-region-score 0`, and 0.6.0 uses `--max-evalue inf`; both use `--min-shared-kmers 0`. This is not a comparison of the default output filters. The masking-count figure applies E ≤ 10 afterwards. The paired scatterplots show all pairs with finite E-values in both releases.

The [analysis script](../scripts/compare_release_evalues.py) provides `prepare`, `summarize --raw <job-output-directory>`, `masks`, and `plot`. Run `prepare` before bundling its `inputs` directory for the runner. The `masks` command compiles the unchanged Rust SEG module into a temporary reader and records its actual mask bits. Figure generation uses the repository's publication style.

Committed evidence is under [validation/evalues-0.5.0-0.6.0](validation/evalues-0.5.0-0.6.0): input sequences and checksums, compressed per-pair minima with winning-region coordinates, selected DSPP/elastin region rows, counts, mask bits, image identities, and run logs. The full search CSVs are reproducible with the runner; their checksums are recorded separately. The 0.5.0 image reports version 0.5.0 but has no source-revision label; the published artifact is identified by digest. The 0.6.0 image also records its source revision.

Sherlock job 56196159 completed in 2 minutes 15 seconds with peak resident memory 2,077,212 KiB, within its allocation of 4 CPUs and 16 GB. The first attempt stopped on an empty Bash array after indexing; its corrected successor produced all comparisons.
