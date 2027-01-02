# Kmerseek

How kmerseek scores a region and gives it an E-value is explained, with sliders on every quantity, at [seanome.github.io/kmerseek](https://seanome.github.io/kmerseek/) (source in `docs/`).

> **E-value default:** `region-length-scaled` accepts more conservative scoring to limit false positives from low-complexity regions. This may also lose true matches at a fixed cutoff; the decoy benchmark does not measure that sensitivity cost. It is **not** the closest rule to the expected count in the BCL-2 decoy figure: panel c (`region-scaled`) is closer than panel d (the default) at E ≤ 10. See [the side-by-side counts and why the default differs](docs/evalues-0.5.0-vs-0.6.0.md#the-default-accepts-more-conservative-scoring-to-limit-low-complexity-false-positives).

## Compiling on Mac

You may need to add these magical `export` commands to make your Python install work:

```bash
export MACOSX_DEPLOYMENT_TARGET=10.15 \
	&& export PYTHON_CONFIGURE_OPTS="--enable-framework" \
	&& export PYTHON_SYS_EXECUTABLE="$(which python)" \
	&& export PYO3_PYTHON="$(which python)" \
	&& export PYTHONPATH="/Users/olga/anaconda3/envs/kmerseek-dev/lib/python3.13/site-packages:$PYTHONPATH" \
	&& export DYLD_FALLBACK_LIBRARY_PATH="/Users/olga/anaconda3/envs/kmerseek-dev/lib:$DYLD_FALLBACK_LIBRARY_PATH" \
	&& export RUSTFLAGS="-C link-arg=-undefined -C link-arg=dynamic_lookup"
```

It may look like this:

```bash
export MACOSX_DEPLOYMENT_TARGET=10.15 \
        && export PYTHON_CONFIGURE_OPTS="--enable-framework" \
        && export PYTHON_SYS_EXECUTABLE="/Users/olga/anaconda3/envs/kmerseek-dev/bin/python" \
        && export PYO3_PYTHON="/Users/olga/anaconda3/envs/kmerseek-dev/bin/python" \
        && export PYTHONPATH="/Users/olga/anaconda3/envs/kmerseek-dev/lib/python3.13/site-packages:$PYTHONPATH" \
        && export DYLD_FALLBACK_LIBRARY_PATH="/Users/olga/anaconda3/envs/kmerseek-dev/lib:$DYLD_FALLBACK_LIBRARY_PATH" \
        && export RUSTFLAGS="-C link-arg=-undefined -C link-arg=dynamic_lookup"
```

## Testing

Run real-world examples like:

```bash
cargo run --example test_bcl2_processing
```

## Removing low-complexity k-mers

Low-complexity k-mers -- homopolymer runs like a poly-glutamate tract (`EEEEE`) or,
under a reduced alphabet, an all-hydrophobic window (`hhhhh`) -- are abundant and
carry little discriminative signal. Pass `--remove-low-complexity` at index time to
drop them:

```bash
kmerseek index -i proteome.fasta --ksize 10 --alphabet hp_lehninger2 --remove-low-complexity
```

A k-mer is dropped when its **encoded** window is a run of one symbol. Under
`protein20` that is a raw homopolymer. Under a reduced alphabet it also catches windows
that aren't raw homopolymers but collapse to one class -- `LIVMA` is five different
residues that all encode to `h` under the Lehninger split, and `EEEDD` encodes to
`ccccc` under `dayhoff6`.

Indexing reports what was removed, so you can tell whether the flag mattered:

```
Removed 75 of 9063 k-mer windows as low-complexity (0.83%)
```

The setting is **stored in the index**, and `kmerseek search` reads it back and
builds query sketches the same way. You don't repeat the flag when searching, and
search says plainly what the index holds and what it is doing:

```
Index: low-complexity k-mers were REMOVED when it was built
This search: low-complexity k-mers are REMOVED from query sketches (matching the index)
```

Pass `--remove-low-complexity` (or `--remove-low-complexity false`) to `search`
only to override that deliberately. Disagreeing with the index is allowed but
warned about:

```
This search: low-complexity k-mers are REMOVED from query sketches (--remove-low-complexity)
WARNING: this disagrees with the index. Containment is intersection / query_size,
so k-mers present on only one side still count toward the denominator and skew scores.
```

Results carry the setting too, in a `remove_low_complexity` column next to
`ksize`/`scaled`/`moltype`, so a CSV is self-describing without the command line
that produced it. It is a column rather than a `#` comment line because a comment
would break `pl.scan_csv` and every other plain CSV reader.

That symmetry matters. Containment is `intersection / query_size`, so if the index
dropped these k-mers but queries kept them, they'd match nothing while still
inflating the denominator -- deflating scores for exactly the queries containing
low-complexity regions.

Auto-generated filenames gain a `.nolowcomplexity` segment, so builds with and
without removal coexist instead of overwriting each other. Every name also carries the
`--pr-same-from` rule the index stores:

```
proteome.fasta.hp_lehninger2.k10.scaled1.pr-same-from-region-length-scaled.kmerseek.rocksdb  # default
proteome.fasta.hp_lehninger2.k10.scaled1.nolowcomplexity.pr-same-from-region-length-scaled.kmerseek.rocksdb
```

The second is `--remove-low-complexity`.

Removal is **off by default**.

Because every generated name carries the rule, a pipeline that predicts the name kmerseek
0.5.1 gave an index must add `.pr-same-from-<rule>` before `.kmerseek.rocksdb`, or pass
`--output`. A cache that names indexes without the rule can hold a 0.5.1 index, which is
searched as `region`, next to new ones: pass `--pr-same-from` to both `kmerseek index`
and `kmerseek search`, or put the rule in the name. The search CSV's `pr_same_from` column
writes `pair`, also for a search given `--pr-same-from protein`.

Note that only *exact* homopolymers are dropped -- a near-homopolymer such as
`hhhhhhhhhp` is kept.

### Indexing a large proteome: `--scaled`

Nearly all of an index's cost is per k-mer: at k=10 each residue adds about 660
bytes of k-mer bookkeeping during indexing on top of ~20 bytes that do not depend on
the k-mer count, and about 79 bytes on disk. `--scaled N` keeps only the k-mers whose
hash falls in the lowest `1/N` of the hash space (FracMinHash), so the same k-mer is
kept or dropped in every sequence and the per-k-mer cost falls almost linearly with N:

```bash
kmerseek index -i uniref50.fasta.gz --ksize 10 --scaled 5
```

| `--scaled` | indexing memory per residue | index on disk per residue |
|---|---|---|
| 1 | 683 B | 79 B |
| 2 | 362 B | 40 B |
| 5 | 162 B | 17 B |
| 10 | 87 B | 9.7 B |

(Measured on a 55,486-sequence UniRef50 sample at k=10, protein20. The memory column
is for the indexer in this release, which holds every k-mer in memory until the index
is written; with it, Swiss-Prot's 208 M residues need ~140 GB at scaled=1 and ~18 GB
at scaled=10.)

The value is stored in the index and search reads it back, so `search` takes no
`--scaled` flag and cannot disagree with the database.

What sampling costs is sensitivity to short matches. A matched region is reported
from any one of its k-mers that survived the cutoff: search grows that k-mer back out
along the stored sequences to the full exact match, so a reported region is always
the whole match, never a fragment. A match none of whose k-mers survived is missed.
A region with `n` k-mers survives with probability `1 - (1 - 1/N)^n`: at
`--scaled 5`, a 12-residue match at k=12 (one k-mer) is found 20% of the time, a
19-residue match (8 k-mers) 83% of the time. The `region_n_shared_kmers` column then
counts surviving k-mers, and the region's expected chance count of shared k-mers
(`region_expected_shared_kmers`) is summed over the same survivors, so the two stay
comparable.

![CED9 vs BCL2 regions at scaled 1, 2, 5 and 10](docs/images/scaled_region_survival.png)

Choose N from the shortest match you need to see reliably, not from k. The cap is 10.

## Extending matched regions past the exact seed

A matched region is a maximal run of shared k-mers: one position where the encoded
query and target disagree ends it. Between remote homologs the HP pattern is conserved
per position (the copy rate, Cohen's κ, is about 0.45 at 20-30% identity) far better than
any 23-residue stretch of it is conserved exactly (most such pairs share no exact
23-mer at all), so an exact run is better read as a seed than as the match.

`--extend-mismatch-penalty C` grows each region outward along the encoded sequences,
scoring +1 per agreeing position and -C per disagreeing one, and stops when the running
score has fallen more than `--extend-xdrop X` (default 8) below its best. X is the give-up margin
(BLAST calls this rule the X-drop). Two seeds on one diagonal whose extensions meet
become one region.

A search extends by default. `kmerseek index` stores a Karlin-Altschul fit (below) for
penalty 2 and give-up margin 8, and a search without `--extend-mismatch-penalty` uses the
penalty and give-up margin of that fit, also when it counts Pr(same) by another
`--pr-same-from` than the fit was made with (only the fit's K then goes unused).
`--extend-mismatch-penalty 0` keeps regions exact, and so does an index built with
`--ka-queries 0`, which holds no fit.

Both walks on the BH1 seed of CED9 against BCL2 (`hp`, k=12, penalty 2, give-up margin
8). A side keeps residues only up to its best running score. To the left the first two
classes differ, so the score starts at -4, never rises above 0, and nothing is kept. To
the right the score climbs to +1 after 7 residues, and the walk stops once it has fallen
9 below that peak, keeping the 7. `scripts/plot_xdrop_walk.py` draws this from the JSON
`kmerseek pair` writes.

![The walk on both sides of the BH1 seed: residues, classes, and the running score](docs/images/xdrop_walk_bcl2_ced9_bh1.png)

([SVG version](docs/images/xdrop_walk_bcl2_ced9_bh1.svg))

```bash
kmerseek search -q query.fasta -t proteome.db --ksize 10 --alphabet hp \
    --output hits.csv
```

What changes in the CSV: `region_start`/`region_end` and the target coordinates cover
the extended span, `region_length` with them; `region_n_shared_kmers` still counts
exact shared k-mers (the seeds), so it no longer equals `region_length - ksize + 1`;
and a new column `region_n_mismatches` says how many positions inside the region
disagree. The region's expected chance count of shared k-mers is summed over the
extended span while its shared k-mer count stays exact, so extension can only make that
comparison more conservative. With `--extend-mismatch-penalty 0` every region is exact and
`region_n_mismatches` is 0.

Two more columns come with extension. `region_ka_bits` and `region_ka_evalue` score the
extended region as an ungapped alignment in the encoded alphabet with Karlin-Altschul
statistics (Karlin & Altschul 1990, the statistics behind BLAST):

```
S    = matches - C × mismatches
E    = K × m × n × e^(-λS)
bits = (λS - ln K) / ln 2
```

`m` is the query's length in the encoded alphabet. `n` is the number of residues in the
database, counted when the index is built: the same `n` as the run E-value below. `K` is
fitted with that same `n`, and takes up the scaled factor, so a `K` measured at one
`--scaled` does not carry over to another. `λ` is solved
per region from class compositions (after Schäffer et al. 2001): the chance `u` that a
query and a target position fall in the same class, `region_pr_same`, follows the index's
stored rule unless search overrides it. New indexes default to `region-length-scaled`;
`--pr-same-from pair` uses the two whole proteins (see [Which `--pr-same-from` to
use](#which---pr-same-from-to-use)). This probability gives λ as the positive root of
`u e^λ + (1 - u) e^(-Cλ) = 1`. When `u ≥ C / (1 + C)` no positive root exists, which is
what two hydrophobic runs look like, and the region gets 0 bits and an empty
`region_ka_evalue`: agreement is what those two stretches do by default. Its
`region_evalue` is then the run E-value times the step factor, (1 − Pr(same)) /
ln(1 / Pr(same)), which corrects for run lengths being whole numbers (see [One cutoff
across alphabets](#one-cutoff-across-alphabets)). The same happens on every row when the
index has no fit for the penalty and none can be made: the regions are still extended,
and the log says why there is no K. `K` is the fraction of the m × n cells that can start
a region. It depends on the alphabet, the seed length, the penalty, the give-up margin
and the database, so `kmerseek index` fits it on the index itself (`--ka-queries`, 200 by
default): it searches that many of the index's own sequences against it, and reads K and
a correction to λ, `r_database`, off the straight line that ln(regions at score S) makes
against S below the related pairs.
A search with the penalty and give-up margin the index was fitted for reads the fit
back; with another pair it fits its own before searching, or takes `--ka-k` (and
`--ka-r-database`, to use a fit made on another index; search with the `--pr-same-from`
in that fit's `--ka-survival-out` CSV, since K depends on it). To search one index at several
penalties without fitting on every search, store a fit for each with `kmerseek calibrate
--target proteome.db --extend-mismatch-penalty 1.5 --extend-xdrop 6`. It takes the same
fit options as `kmerseek index` and opens the index read-write, so run it while no search
has the index open.
[docs/evalue.md](docs/evalue.md) explains every quantity and the fit, with the figures.
On 200 SCOPe40 domains against SCOPe40, ranking pairs by `region_ka_evalue` instead of
the Poisson region score that kmerseek 0.5 ranked by raised the share of same-superfamily relatives found before the
first different-fold hit from 0.0012 to 0.066 (the exact k=23 arm: 0.0029), with no
different-fold hit at E <= 0.01.

```bash
kmerseek index --input proteome.fasta --output proteome.db --ksize 10 --alphabet hp
kmerseek search -q query.fasta -t proteome.db --ksize 10 --alphabet hp \
    --output hits.csv
```

`--chain-max-gap G --chain-max-shift D` chains extended regions that follow each other on
both sequences, at most G residues apart on the query and each within D diagonals of the
chain's first region (a net indel of up to D from it), into one region scored with Karlin & Altschul's (1993) statistic
for a sum of region scores; `region_n_chained` says how many regions a row is made of. A
domain that no single gapless run covers becomes one call, unless that call's E-value would
be higher than its strongest member's: then the weaker end region is written as its own
row and the rest is chained again (see "E-values in the CSV" below for BCL-xL against BOK, where this keeps a 100-residue region and a weak
16-residue one apart). On SCOPe40 domains it changes
ranking little (chains form in 2% of regions at 30/10); its purpose is region-level
transfer, where a call has to cover a domain to carry its label. A chained row's
`region_ka_evalue` takes the database size as the number of targets times the target's
length; an unchained row's takes it as the database's residues. The two are close, not identical,
so `region_evalue_source` says `ka_chain` for a chained row and `ka` for a single region.

## E-values in the CSV

`kmerseek search` writes a target only if its lowest `region_evalue` is at most
`--max-evalue`, 10 by default (BLAST's default). Every region of a written target is
written, including regions above the cutoff. Turning chaining on (`--chain-max-gap`) never
drops a target that the same search without chaining writes: a chain whose E-value would be
higher than its strongest member's is not made. Its weaker end region becomes its own row,
and the rest is chained again together with the regions after it. Chaining can add
targets, chance ones included: a chain made of weak regions can pass a cutoff that each of
its members fails. In the [release 0.6.1 check](docs/release-0.6.1/check.md) at
`--chain-max-gap 100 --chain-max-shift 50`, 7 to 17 more pairs with a shuffled protein passed
E <= 10 than without chaining, depending on the alphabet.
`--max-evalue inf` writes every target that passes the other
filters.

BCL-xL against BOK in the 25 test proteins is such a case (HP alphabet, k = 12, the
search in `test_cli_chaining_never_drops_a_pair`). Each matched region lines the two
stretches up residue for residue, with no gaps. The strong region (E = 0.00047) pairs
BCL-xL's BH1 and BH2 motifs with BOK's, with BOK's residue numbers 17 lower throughout.
The weak region (E = 36) pairs BCL-xL's BH3 motif with the residues just after BOK's BH3,
with BOK's numbers 5 lower. Joined, the two would score E = 0.0013, worse than the strong
region alone, so they stay two rows. The same two regions appear at k = 15 in the release
check, which uses the index's own Karlin-Altschul fit: E = 0.021 and 423. At gap 100, shift
50, 0.6.0 joined them into a chain at E = 0.031, and 0.6.1 keeps them apart. Motif positions
are from UniProt (Q07817, Q9UMX3).
The figure shows all eight matched regions of the pair (a), the two that chaining would
join, and both of those residue by residue (b, c). It is drawn by
`scripts/plot_bclxl_bok_regions.py`.

![BCL-xL against BOK: the eight matched regions, the chain that is not made, and the strong and weak regions residue by residue](docs/images/bclxl_bok_matched_regions_hp_k12.png)

How many chance targets get through was measured in an exact search: one that does not
extend regions past their runs of shared k-mers (`--extend-mismatch-penalty 0`, or no
`--extend-*` flag on an index with no Karlin-Altschul fit). Each of the 25 BCL-2-like test proteins was searched against
decoys: those proteins shuffled 20 times each, keeping their counts of adjacent residue
pairs (see "One cutoff across alphabets" below). A query's own 20 shuffles are left out, so
that is 25 x 480 = 12,000 chance pairs. E <= 10 let 157 to 210 of them through, depending
on the alphabet; an E-value that counted chance exactly would let 240 through. So expect a
few chance targets per query at the default, and cut lower in the CSV for a stricter list.

For CED-9 against the 25 proteins in an exact search (`hp_lehninger2`, k=12), E <= 10
keeps 8 of them, 4 with a Pfam Bcl-2 domain (vermillion). The filled circles are that
search; the open circles are the
same search extended with `--extend-mismatch-penalty 2` and a K given by hand
(`--ka-k 0.03`), not fitted:

![Each target's lowest region E-value for CED-9 against the 25 BCL-2-like proteins, against the --max-evalue 10 cut](docs/images/evalue_cut_ced9_bcl2_25_hp_k12.png)

Every row is one matched region, and every row gets an E-value. `region_ka_evalue` and
`region_run_evalue` are the number of regions at least this good that an unrelated query
would turn up in the whole database. When a region has no Karlin-Altschul E-value
(`region_evalue_source` is `run_step`), `region_evalue` is `region_run_evalue` times the
step factor ([One cutoff across alphabets](#one-cutoff-across-alphabets)), so a cutoff on
it passes as many chance regions as it says on average over where the cutoff falls, not
one region's expected count. Rank
and filter by `region_evalue`. A value that could not be computed is an empty field,
never `inf`. Filter with a CSV reader, not awk: `query_name` and `target_name` are FASTA
headers, which hold spaces and sometimes commas, so awk's fields do not line up with the
columns. In Python, `df = pandas.read_csv(path); df[df.region_evalue <= 10]` drops
the empty fields too, since they read as NaN.

| column | what it is | on which rows |
|---|---|---|
| `region_run_length` | L, the longest run inside the region where query and target are in the same class at every position. The region's length for an exact region; the longest stretch without a mismatch for an extended one. | all |
| `region_pr_same` | Pr(same), the chance that one query position and one target position fall in the same class, counted by default from the region's own agreeing positions, scaled by the overlap of the two proteins' compositions less as the region grows (`region-length-scaled`; `--pr-same-from` has four other ways, see [Which `--pr-same-from` to use](#which---pr-same-from-to-use)) | all |
| `region_run_evalue` | Pr(same)^L × ((1 − Pr(same)) × m × n + diagonals), below | all |
| `region_run_evalue_midp` | `region_run_evalue` × (1 + Pr(same)) / 2, the mid-p run E-value (below). Kept for older notebooks; to compare alphabets, use `region_evalue` | all |
| `region_ka_evalue` | the Karlin-Altschul E-value of an extended region (above) | extended regions whose own `region_pr_same` gives λ > 0, in a search with a K (a fit stored in the index, a fit made at search time, or `--ka-k`); empty otherwise |
| `region_evalue` | `region_ka_evalue` when present, otherwise `region_run_evalue` × (1 − Pr(same)) / ln(1 / Pr(same)) ([One cutoff across alphabets](#one-cutoff-across-alphabets)) | all |
| `region_evalue_source` | `ka`, `ka_chain` (a chain of regions, above), or `run_step` (the run E-value times that factor) | all |
| `pr_same_from` | the `--pr-same-from` value `region_pr_same` was counted by, e.g. `region-scaled`; the same on every row of a search | all |

`region_evalue` is never the smaller of the two E-values. Picking the better of two tests
makes a region look more significant than either test says.

### Which one to use

Use `region_evalue`. It is `region_ka_evalue` when the region has one, otherwise
`region_run_evalue` times the step factor, and `region_evalue_source` says which (`ka`,
`ka_chain` or `run_step`):

- in an exact search (`--extend-mismatch-penalty 0`, or no flag on an index with no fit),
  every row is `run_step`;
- in an extended search, a row is `ka` (or `ka_chain`) when the region's own
  `region_pr_same` gives λ > 0 (Pr(same) below C / (1 + C), 2/3 at penalty 2) and there is
  a K, and `run_step` when it gives no positive λ or there is no fit.

Three of CED9's regions against the 300 human proteins in
`tests/testdata/fasta/uniprotkb_BCL2_AND_model_organism_9606_2025_02_06.fasta.gz`,
`hp_lehninger2` k=19, with `--pr-same-from region` on the index and both searches, searched
once with `--extend-mismatch-penalty 0` (exact) and once with `--extend-mismatch-penalty 2`
(query positions as in the CSV, counted from 0):

| target | search | query span | length | mismatches | L | `region_run_evalue` | `region_ka_evalue` | `region_evalue` | source |
|---|---|---|---|---|---|---|---|---|---|
| RTN3_HUMAN | exact | 198-221 | 23 | 0 | 23 | 2.5 | empty | 1.8 | `run_step` |
| RTN3_HUMAN | extended | 198-221 | 23 | 0 | 23 | 2.5 | 5.8 | 5.8 | `ka` |
| CUL1_HUMAN | exact | 152-172 | 20 | 0 | 20 | 16.0 | empty | 11.5 | `run_step` |
| CUL1_HUMAN | extended | 139-188 | 49 | 7 | 20 | 16.5 | 0.53 | 0.53 | `ka` |
| BCL2_HUMAN | exact | 162-181 | 19 | 0 | 19 | 79.5 | empty | 58.6 | `run_step` |
| BCL2_HUMAN | extended | 162-188 | 26 | 2 | 19 | 51.7 | 32.1 | 32.1 | `ka` |

These numbers come from a run of the commands in `scripts/plot_evalue_columns_ced9.py`.

In the exact search `region_evalue` is `region_run_evalue` times the step factor,
(1 − Pr(same)) / ln(1 / Pr(same)), 0.72 to 0.74 here
([One cutoff across alphabets](#one-cutoff-across-alphabets)).
`region_run_evalue` looks only at the longest exact run (L), which is the same in both
searches. Its Pr(same) is counted from the region's positions, so it changes where the
region grew: BCL2's goes from 79.5 to 51.7. `region_ka_evalue` scores the whole extended
region. CUL1's region grew from 20 to 49 positions with 7 mismatches, and its
`region_evalue` dropped from 11.5 to 0.53. RTN3's region did not grow, and the
Karlin-Altschul value is 2.4 times the run value: the run E-value assumes positions are
independent, while K for `region_ka_evalue` was fitted on the database's own proteins
(`r_database` 0.90, K 0.0028 for this index). Over all 63 regions of the extended search:

![region_ka_evalue against region_run_evalue for CED9 vs 300 human proteins](docs/images/evalue_columns_ced9_bcl2_human_k19.png)

Drawn by `scripts/plot_evalue_columns_ced9.py`, which lists the commands that made the CSV.
For a region with no mismatch (blue circles) `region_ka_evalue` is 0.77 to 2.4 times
`region_run_evalue`. For a region that grew past mismatches (orange triangles) it is 0.03
to 0.77 times: the mismatches it crossed are paid for, and the matches past them count.

The run E-value counts each run once, where it starts. Inside a diagonal (one offset
between query and target) a run starts where the position before it disagrees, which
happens with chance 1 − Pr(same). That part, (1 − Pr(same)) × m × n × Pr(same)^L, is the
Karlin-Altschul E-value for +1 per match with no mismatch allowed, where λ = ln(1 / Pr(same))
and K = 1 − Pr(same). The first position of a diagonal has no position before it, so a run
can start there with no disagreement. A query of m residues against a target of t residues
has m + t − 1 diagonals, `db_n_targets` × (m − 1) + n over the database, and each adds
Pr(same)^L. That second part is about 1% of the total at Pr(same) 0.5. It takes over as
Pr(same) nears 1, when both sequences are almost all one class: then almost no position
inside a diagonal starts a run, but every diagonal still holds one, so the E-value stays
large and changes smoothly with Pr(same). Counting k-mers instead of runs would count a run
of L positions L − k + 1 times, since overlapping k-mers share k − 1 positions.

`m` is the query length and `n` the database's residue count, counted when the index is
built (kmerseek ≥ 0.5; older indexes must be rebuilt). The value is a little high, never
low: it counts the last L − 1 positions of each diagonal as possible starts too. For a
280-residue query against one 400-residue target at Pr(same) 0.5 and L = 19 it is 1.12
times the exact count.

On sequences whose letters are drawn independently, the formula predicts how many runs
an exact search reports. At `hp_lehninger2` the search finds 225 runs of 20 or more where
the formula predicts 201.5; at `gbmr4`, 50 runs of 17 or more against 61.6, both within
3 standard deviations (test `region_run_evalue_matches_runs_between_random_sequences`).

Real proteins are not random, so the run E-values were also measured on decoys. The 25
BCL-2-like test proteins were searched against 500 decoys, exact search. Each decoy is one
of the proteins shuffled with its dipeptide counts kept, 20 per protein
(`shuffle_fasta_2mer.py --seed 1`).

A query's own 20 shuffles are left out of the count. A shuffle that keeps every adjacent
residue pair keeps short exact stretches of its source: at `protein20` k=5 a query and its
own shuffles share 708 runs of 5 or more where the run model predicts 135. A real database
holds no shuffle of the query. On the other 480 decoys a calibrated E-value gives about 24
query-target pairs with a best region at E <= 1 (one per query) and 240 at E <= 10. Pairs
called, with Pr(same) from each region (`--pr-same-from region`) and from the two whole
proteins (`--pr-same-from pair`):

| alphabet | k | E <= | run, region | mid-p, region | run, proteins | mid-p, proteins | calibrated |
|---|---|---|---|---|---|---|---|
| `hp_lehninger2` | 15 | 1 | 4 | 5 | 6 | 11 | 24 |
| `hp_lehninger2` | 15 | 10 | 107 | 153 | 157 | 207 | 240 |
| `hp_lehninger2` | 12 | 1 | 4 | 5 | 6 | 11 | 24 |
| `hp_lehninger2` | 12 | 10 | 107 | 153 | 157 | 207 | 240 |
| `gbmr4` | 10 | 1 | 18 | 30 | 28 | 38 | 24 |
| `gbmr4` | 10 | 10 | 141 | 177 | 178 | 246 | 240 |
| `protein20` | 5 | 1 | 6 | 7 | 7 | 18 | 24 |
| `protein20` | 5 | 10 | 66 | 89 | 87 | 125 | 240 |

"run" is `region_run_evalue` and "mid-p" is `region_run_evalue_midp`. With Pr(same) from
each region, both let through fewer decoy pairs than a calibrated E-value would, in every
row. Run lengths are whole numbers, and one more agreeing position multiplies the run
E-value by Pr(same). So the runs that pass E <= 10 have E-values anywhere from
10 × Pr(same) to 10: from 5 at `hp_lehninger2` (Pr(same) about 0.5), from 0.6 at
`protein20` (about 0.06). The mid-p run E-value (Lancaster 1961) averages the expected
counts of runs of at least L and of more than L, which puts the cut halfway along one
step. It is closer to calibrated in every row at E <= 10; with Pr(same) from the whole
proteins it lets through too many at `gbmr4`. It is reported beside `region_run_evalue`
and is never `region_evalue`. Neither replaces measuring the cut on decoys of your own
database (test `region_run_evalue_on_2mer_shuffled_decoys`).

![Runs counted against predicted on random sequences, and decoy pairs called at each run E-value cutoff](docs/images/run_evalue_checks.png)

(a) Random sequences: counted minus predicted runs, in Poisson standard deviations, for
each minimum run length L0. The formula counts start positions a run cannot use at the
end of each sequence; the dashed line is the shortfall that alone gives, and it explains
the short L0 the test leaves out. (b) Decoys at `hp_lehninger2`, without each query's own
shuffles, with Pr(same) from each region: pairs called at each run E-value cutoff, below the calibrated count (black) at
every cutoff; k = 12 and k = 15 give the same counts, so their lines lie on top of each
other. Drawn by `scripts/plot_run_evalue_checks.py`.

### One cutoff across alphabets

L is a whole number, and one more agreeing position multiplies the run E-value by
Pr(same). So a cut at E <= x passes chance runs whose own run E-values lie anywhere from
Pr(same) × x up to x. Averaged over where the cut falls in that step, the cut passes
fewer than x chance runs: x × (1 − Pr(same)) / ln(1 / Pr(same)). That share is the step
factor; the name is for the whole-number step in L that causes it. For a region with no
Karlin-Altschul E-value, `region_evalue` is the run E-value times the step factor:

```text
E_step = E_run × (1 − Pr(same)) / ln(1 / Pr(same))
E_run  = Pr(same)^L × ((1 − Pr(same)) × m × n + n_targets × (m − 1) + n)
```

- E_step: `region_evalue`, on rows whose `region_evalue_source` is `run_step`.
- E_run: `region_run_evalue`, the plain run E-value.
- Pr(same): the chance that one query position and one target position are in the same
  class, from the `--pr-same-from` rule (`region_pr_same`).
- L: the longest run of agreeing positions in the region (`region_run_length`).
- m: the number of residues in the query.
- n: the number of residues in the database, stored in the index.
- n_targets: the number of proteins in the database.

The step factor is 0.72 with two classes (Pr(same) about 0.50), 0.66 at `gbmr4` (0.41)
and 0.33 at `protein20` (0.060), with Pr(same) from Swiss-Prot's residue frequencies: a
cut at plain run E-value 10 passes on average 7.2, 6.6 and 3.3 chance runs. The mid-p
value multiplies by (1 + Pr(same)) / 2 instead, which closes only part of the gap: a cut
at 10 then passes 9.6, 9.4 and 6.3. `region_run_evalue_midp` is kept for
older notebooks; to compare alphabets, use `region_evalue`.

On the BCL-2 decoy test above (each query's own 20 shuffles left out, exact search, so
`region_evalue` is E_step on every row), the pairs called at each cutoff, where a
calibrated E-value calls 2.4, 24 and 240. Each entry gives `hp_lehninger2` k=15 / `gbmr4`
k=10 / `protein20` k=5:

| `--pr-same-from` | E-value | E <= 0.1 | E <= 1 | E <= 10 |
|---|---|---|---|---|
| `pair` | `region_run_evalue` | 0 / 3 / 1 | 6 / 28 / 7 | 157 / 178 / 87 |
| `pair` | `region_evalue` | 0 / 4 / 4 | 15 / 40 / 42 | 216 / 259 / 274 |
| `region` | `region_run_evalue` | 0 / 2 / 1 | 4 / 18 / 6 | 107 / 141 / 66 |
| `region` | `region_evalue` | 0 / 4 / 1 | 8 / 31 / 16 | 156 / 195 / 106 |
| `region-scaled` | `region_run_evalue` | 0 / 3 / 1 | 4 / 25 / 7 | 129 / 164 / 82 |
| `region-scaled` | `region_evalue` | 0 / 6 / 4 | 12 / 41 / 34 | 184 / 238 / 231 |
| `region-length-scaled` (default) | `region_evalue` | 0 / 4 / 4 | 9 / 35 / 34 | 157 / 209 / 210 |
| `region-database` | `region_evalue` | 0 / 4 / 4 | 8 / 37 / 49 | 158 / 225 / 213 |

At E <= 10 the `region_evalue` counts of the three alphabets are within 1.3 times of each
other under `pair` and `region-scaled`, where the plain run E-value is 2 times apart.
Under `region`, `protein20` stays low, at 106. Under the default, `region-length-scaled`,
they are 157, 209 and 210: 1.3 times apart, and all below 240.

The cost: `region_evalue` can call more chance hits than its cutoff says. At E <= 1 it
calls 40 pairs at `gbmr4` and 42 at `protein20` under `pair`, where 24 is calibrated.
40 and 42 are 1.7 and 1.8 times the calibrated 24: inside 0.5 to 2 times, but too many.
The most at E <= 1 or 10 is 49, at `protein20` under `region-database`, 2.0 times. At
E <= 0.1 the counts are small: the most is 6, at `gbmr4` under `region-scaled`, where 2.4
is calibrated. The step
factor is right on average over where a cutoff falls, not for every set of proteins. At
`gbmr4` it calls
more than 24 under every rule (31 to 41), and at `protein20` under every rule but `region`
(34 to 49). The plain `region_run_evalue` goes over 24 only at `gbmr4`, under `pair` (28),
`region-scaled` (25) and `region-database` (27).
These are 25 proteins and 480 decoys, not a proteome (test
`region_run_evalue_on_2mer_shuffled_decoys`).

![Chance pairs called at E <= 10 by the plain run E-value and by region_evalue, for three alphabets under each --pr-same-from value](docs/images/run_evalue_step_bcl2_decoys.png)

Open blue circles are `region_run_evalue`, as in the figure of the five `--pr-same-from`
values below, filled vermillion circles `region_evalue`, and the dashed line is the
calibrated 240 pairs. Drawn by `scripts/plot_run_evalue_step_decoys.py`.

**Panel c is closer to the dashed line than panel d in all three alphabets.** For `region-scaled`, observed/expected is 0.77, 0.99 and 0.96; for the default, it is 0.65, 0.87 and 0.88. The ideal ratio is 1, not an E-value of 1. This figure supports better aggregate calibration for `region-scaled` at this cutoff, not superiority of the default.

The default also accounts for the low-complexity failure below: full scaling makes the human-proteome DSPP chance match's run E-value about 0.00017, versus 3.9 with length-dependent scaling. The latter's reported `region_evalue` is about 3.3: above 1, but still retained at the default cutoff of 10. This is a tradeoff, not proof that `region-length-scaled` is best calibrated everywhere. [Full comparison, denominators and limits](docs/evalues-0.5.0-vs-0.6.0.md#the-default-accepts-more-conservative-scoring-to-limit-low-complexity-false-positives).

For an extended region with a Karlin-Altschul E-value, `region_evalue` is that value,
without the factor. The factor is worked out for run lengths only. At penalty 2 the
Karlin-Altschul score is a whole number too, and whether its fitted K already takes that
step into account has not been measured: the decoy test above is an exact search.

### Pr(same) in low-complexity regions

Both E-values depend on Pr(same). Counted from the two whole proteins (`--pr-same-from pair`), they
are 10 to 113 times too small for proteins of 300 residues or more that SEG marks as at least
15% low-complexity (notebook 344, seanome/2024-kmerseek-analysis PR 174). Inside such a
region nearly every position on both sides is in one class, so a long run of agreeing
positions is expected there, but the whole proteins can still give Pr(same) near 0.5.

`--pr-same-from pair` counts Pr(same) from the two whole proteins, so in an
extended search it calls both decoys below significant: the DSPP decoy against TBC1D10B at
a `region_evalue` of 3.6e-4 and the elastin decoy against FMN2 at 1.6e-18. These use the
human proteome's m and n and notebook 344's K and r_database, given by hand
(`--ka-k 0.0008 --ka-r-database 0.738`): that fit was made under `region`, and a fit made
under `pair` can give another K (test
`nb344_examples_under_each_pr_same_rule`). Both are Karlin-Altschul E-values (source
`ka`), so the step factor does not touch them. Under `region` they get 6.4 and 1.3
million, the run E-value times the step factor (source `run_step`), and under the default,
`region-length-scaled`, 3.3 and 1.2 million. With `pair` on queries or databases with
low-complexity stretches, add `--seg-mask`.

`--pr-same-from region` counts Pr(same) from each region's own positions. A region is
found because its positions agree, so its residues lean toward the classes that agree
most, and their plain composition would make every E-value too large. The count undoes
that lean. If both sequences are locally random with the same class shares, an agreeing
position is in class c with chance proportional to the square of that share. So the
shares f_c of the region's agreeing positions give

```text
Pr(same) = 1 / (sum over classes c of sqrt(f_c))^2
```

with 2 pseudo-counts per class taken from the whole proteins, for alphabets whose classes
a short region does not all show. A run all in one class gets Pr(same) 1, which is no
evidence. Between random two-class sequences this gives 0.43 to 0.55 of the expected
chance runs, against 0.59 to 0.78 from the whole proteins and 0.19 to 0.25 from the
region's plain composition (`scripts/region_pr_same_null.py`).

![The DSPP decoy against TBC1D10B residue by residue, the E-value under each rule for three examples, and decoy pairs called at each cutoff under both rules](docs/images/region_pr_same_nb344.png)

(a) Notebook 344's worst run E-value: a dipeptide shuffle of DSPP against the KE repeat of
TBC1D10B. (b) What each rule reports for that region, for a dipeptide shuffle of elastin
against FMN2's proline-rich stretch, and for CED-9 against BCL2, a real match.
`--seg-mask` (SEG, window 12, 2.2 and 2.5 bits) drops seeds that touch a low-complexity
residue: it removes both chance regions, and it would also hide any real match between
low-complexity regions, so it is off by default. (c) The cost on ordinary sequence: on the
BCL-2 decoys above (other proteins' shuffles only), counting from the region calls 107
pairs at E <= 10 where the whole proteins call 157 (240 is calibrated). Tests `region_run_evalue_holds_in_a_low_complexity_region`
and `nb344_examples_under_each_pr_same_rule`; drawn by `scripts/plot_region_pr_same_nb344.py`.

On the 500 decoys against the 25 BCL-2-like proteins at hp k = 8 (3.2 million regions),
counting from the region took 1.14 times as long as from the whole proteins, and SEG
masking 1.10 times (median of 7 searches each; test `time_each_pr_same_rule`).

### Which `--pr-same-from` to use

`--pr-same-from` chooses what Pr(same) is counted from. **The default is a compromise:** `region-scaled` is closer to the expected chance-pair count in the E ≤ 10 BCL-2 figure, while `region-length-scaled` limits the low-complexity failure illustrated by DSPP. Neither is uniformly calibrated across the tested alphabets and cutoffs. This setting changes scoring; it does not enable masking. There are five values:

| value | Pr(same) is counted from | use it |
|---|---|---|
| `pair` (also accepted as `protein`) | the two whole proteins of the query-target pair | one value per pair, the same for all its regions; with `region_evalue` the three alphabets are within 1.3 times of each other at E <= 10 (216 to 274 pairs on the BCL-2 decoy test, where 240 is calibrated, so `gbmr4` and `protein20` call too many). It calls chance matches between low-complexity stretches significant: add `--seg-mask` when those matter, or use a region rule |
| `region` | the region's own agreeing positions, with pseudo-counts from the two proteins | whenever `region_evalue` can come from the run E-value (times the step factor): without extension, and with extension where a region gets no Karlin-Altschul E-value (see the cost below) |
| `region-scaled` | the same, times the overlap of the two proteins' class compositions | to compare; of the four region values, its `region_evalue` is closest to calibrated on ordinary sequence at E <= 10 (184, 238 and 231 chance pairs against 240 on the BCL-2 decoy test; at E <= 1 it calls too many under gbmr4 and protein20: 41 and 34 against 24), but see the low-complexity cost below |
| `region-length-scaled` (default) | `region-scaled`, with the overlap's effect fading as the region's agreeing positions grow (the length that counts is the agreeing positions, not the span) | by default: its `region_evalue` calls 157, 209 and 210 chance pairs at E <= 10 on the BCL-2 decoy test (240 calibrated) and 9, 35 and 34 at E <= 1 (24 calibrated); it keeps the two low-complexity decoys below, DSPP against TBC1D10B and elastin against FMN2, not significant at E <= 1 (run E-values 3.9 and 1.4 million; 337 for elastin's 60-position exact run against FMN2, where `region-scaled` gives 0.50), and gives 0.5 to 2 chance hits per query (at a run E-value of 1, read at mid-p) in 16 of 18 searches of 2,000 shuffled human proteins against the yeast and mouse proteomes and of SCOPe40 (below) |
| `region-database` | the region's own agreeing positions, with pseudo-counts from the whole database's composition | to compare; see the caveat below |

`region` supposes the query and the target have the same class composition. Two proteins
never do, so an ordinary region gets a Pr(same) above the whole proteins' value: 0.070
against 0.062 on runs of 7 positions between SCOPe40 domains under protein20, which makes
the run E-value 2.3 times too large. `region-scaled` multiplies by the overlap of the two
compositions, (sum over classes c of sqrt(p_c q_c))^2, where p_c and q_c are the shares
of class c in the query and in the target. That removes exactly that factor. A run all in
one class then gets its `region` value times the overlap, so it counts as more evidence
than under `region`. `region-database` instead takes one
composition, the database's, for both sides of every pair. The index counts that
composition while it is built. An index made by kmerseek 0.5.1 or earlier has none: run
`kmerseek calibrate --target <index> --ka-queries 0` on it once, which counts and stores it
and changes nothing else.

An index holds its fits for one `--pr-same-from` rule, the one given to `kmerseek index`
(`region-length-scaled` if none was). An index that stores no rule, as kmerseek 0.5.1 made them, reads as
`region`, so a search on it without the flag uses `region` and prints a warning saying so.
Without `--output`, every rule, the default included, adds `.pr-same-from-<rule>` to the generated
index name, so a new index never takes the name kmerseek 0.5.1 gave a `region` index, and
`kmerseek index` refuses an output that already holds an index.
`kmerseek search` uses the stored rule unless given another. With another rule it does
not use the stored fits' K: the run E-value is unchanged, since it uses no fit, and an
extended region's Karlin-Altschul K comes from a fit made during the search or `--ka-k`.
Regions are extended at the penalty and give-up margin of the stored fits, which do
not depend on Pr(same). When the index holds a fit, the search prints a warning saying so.
When the index stores a rule but holds no fit for it, a search given no `--extend-*` flag
keeps regions as exact runs and prints a note saying how to extend.
The CSV's `pr_same_from` column says which rule a search used (`pair`, not `protein`).
`kmerseek calibrate` fits with the stored rule and refuses any other; to fit for another
rule, build the index again with it. Fits made with a rule other than `region` are stored
under their own key, `ka_calibration_<rule>` (`ka_calibration_pair` for `pair`), which
kmerseek 0.5.1 does not read.

![Chance pairs called at a run E-value of 10 under each of the five --pr-same-from values, for three alphabets](docs/images/pr_same_rules_bcl2_decoys.png)

The 25 BCL-2-like test proteins against 480 decoys each (other proteins' shuffles, which
have no relatives, so every pair is a chance pair). A calibrated E-value calls 240 pairs
at E <= 10; higher is closer to calibrated, and above the dashed line is too many. Open
circles are `region_run_evalue`, filled circles `region_run_evalue_midp`. `region-scaled`
and `region-database` come closer to 240 than `region` in every panel, and only `pair`
goes over it (gbmr4, 246). `region-length-scaled` sits between `region` and `region-scaled`:
at `region`'s count under hp_lehninger2 (154 against 153), where runs are long and there
are two classes, and near `region-scaled`'s under protein20 (106 against 115). Of the four
region values, `region-scaled` at mid-p comes closest to 240 in all three panels (177, 221
and 115); for `region_evalue`, see [One cutoff across
alphabets](#one-cutoff-across-alphabets). Test `region_run_evalue_on_2mer_shuffled_decoys`; drawn by
`scripts/plot_pr_same_rules_decoys.py`.

On larger databases (seanome/2024-kmerseek-analysis PR 234), chance or different-fold
hits per query at a run E-value of 1, read at mid-p, where 1 is calibrated and the rule
set beforehand was 0.5 to 2. The `region-database` column was measured with an earlier
version of it (kmerseek bb66e4f), which added 2 pseudo-counts per letter seen in the
database rather than per class of the alphabet. The two differ only where a database holds
letters outside the alphabet (X, U, B, Z), so the shipped version has not been rerun on
these searches and its numbers may differ there:

| search | `region` | `region-scaled` | `region-length-scaled` | `region-database` (bb66e4f) |
|---|---|---|---|---|
| 2,000 shuffled human proteins against yeast, 6 alphabets | 0.32 to 1.31 | 0.63 to 1.85 | 0.51 to 1.43 | 0.53 to 1.50 |
| the same against mouse, 6 alphabets | 0.40 to 1.49 | 0.77 to 2.23 | 0.60 to 1.63 | 1.05 to 2.60 |
| SCOPe40, 5,713 real queries, 3 alphabets | not counted at mid-p | 0.54 to 0.83 | 0.45 to 0.77 | 0.68 to 0.90 |
| SCOPe40, 15,177 shuffled queries, 3 alphabets | not counted at mid-p | 0.43 to 0.71 | 0.36 to 0.65 | 0.55 to 0.75 |

`region-scaled` is inside the rule in 16 of its 18 searches and `region-database` in 17
of 18. The misses fall differently. With
`region-database` a few queries collect most of the chance hits: on mouse under dayhoff6,
six shuffled queries have 199 to 349 chance hits each, and on SCOPe40 under protein20, 63
queries have five or more different-fold hits where chance gives 21 (`region-scaled`: 15).
`region-scaled` adjusts for each pair's own compositions, so its two misses (gbmr4 on
mouse at 2.23, hsdm17 on shuffled SCOPe40 at 0.43) are spread over all queries. In these
searches neither value brings the alphabets within 2 times of each other (`region-scaled`
0.63 to 1.85 on yeast, `region-database` 0.53 to 1.50), and `region_evalue` has not been measured
on them.
On the BCL-2 decoy test, `region_evalue` (the run E-value times the step factor) brings the
three alphabets within 1.3 times of each other at E <= 10 under `region-scaled`: 184 to
238 pairs, against 82 to 164 for the plain run E-value. Under `region` it narrows the gap
less, 106 to 195 against 66 to 141. This is the BCL-2 decoy test only, not a proteome (see
[One cutoff across alphabets](#one-cutoff-across-alphabets)).

`region-scaled` has a cost in low-complexity regions too.
Take the DSPP decoy against TBC1D10B above, a chance match of 60 positions where both sides
are in the same class at every position, 58 of them polar and 2 hydrophobic. DSPP is 15%
hydrophobic and TBC1D10B 53%, so their compositions overlap by 0.832, and scaling takes
Pr(same) from 0.715 to 0.595. Over 60 positions the run E-value falls from 7.5 (not
significant at E <= 1) to 1.7e-4 (called significant). With extension, `region_evalue` under
`region-scaled` is the Karlin-Altschul E-value instead, which is 1,071 with the fit notebook
344 made under `region` (K 0.0008, r_database 0.738), so with that fit this region is not
called. Under `region` the region has Pr(same) 0.715, above 2/3, so even an extended search
gives it no positive λ and no Karlin-Altschul E-value: its `region_evalue` is 6.4, the run
E-value 7.5 times the step factor 0.85, still not significant. A fit made under
`region-scaled` can have another r_database, and that moves its Karlin-Altschul E-value:
with the same K, r_database 1.0 gives 39 and 1.3 gives 0.89, which would call it. Extension
protects a region only when it has a Karlin-Altschul E-value, though. That needs a positive
lambda, which at mismatch penalty 2 means Pr(same) below 2/3, and a fit (stored in the index
for the same `--pr-same-from`, made during the search, or `--ka-k`). A region scaled to
Pr(same) 2/3 or more, or any region of a search with `--ka-queries 0` and no fit, gets the
run E-value times the step factor as `region_evalue`, as without extension. Elastin's decoy
against FMN2 is one such region: Pr(same) 0.714, so no Karlin-Altschul E-value, and it stays
not significant only because its run E-value is large: 37,850, and `region_evalue` 32,126
after the step factor 0.849. Test
`region_scaled_calls_the_dspp_low_complexity_decoy_by_its_run_evalue`.

In an exact search the elastin decoy's longest run against FMN2 is elsewhere: 60 positions
starting at FMN2 1119, 59 hydrophobic and 1 polar (h: AFGILMPVWY; p: CDEHKNQRST), every
one in the same class on both sides:

```text
ELN decoy    45  FPGGVLPGAGAAPGGLGVLGVVGAAAAAAD  74
                 hhhhhhhhhhhhhhhhhhhhhhhhhhhhhp
                 ||||||||||||||||||||||||||||||
                 hhhhhhhhhhhhhhhhhhhhhhhhhhhhhp
FMN2       1119  PPPPPLPGAGIPPPPPLPGAGIPPPPPLPR  1148

ELN decoy    75  AAGGFGLPGAGAAGLLGVGAAAGPGLGVGI  104
                 hhhhhhhhhhhhhhhhhhhhhhhhhhhhhh
                 ||||||||||||||||||||||||||||||
                 hhhhhhhhhhhhhhhhhhhhhhhhhhhhhh
FMN2       1149  VGIPPPPPLPGAGIPPPPPLPGAGIPPPPP  1178
```

There `region` gives a run E-value of
518 (`region_evalue` 458) and `region-scaled` gives 0.50 (`region_evalue` 0.42), which
calls this chance match significant (test
`eln_fmn2_exact_run_under_each_region_rule`; k = 19, human-proteome sizes).

`region-length-scaled` is a try at keeping the correction without that cost. A region's
count has two parts: its own A agreeing positions, and alpha pseudo-counts spread by what
the two whole proteins predict (2 per letter present in both proteins). The overlap corrects
the second part only, so it is raised to that part's share, alpha / (A + alpha):

```text
pr_same = region's Pr(same) x overlap^(alpha / (A + alpha))
```

For the DSPP decoy against TBC1D10B, A is 60 and alpha is 4, so the overlap of 0.832
becomes 0.832^(4/64) = 0.989. How fast the overlap fades depends on the alphabet. alpha is
2 per letter present in both proteins (X, B, Z and U count as letters): under protein20 it
is 40 when both proteins hold all 20 amino acids and no other letter. Then a run of 7 keeps
a share of 40/47, nearly the whole overlap, and even 60 agreeing positions keep 40/100,
where hp_lehninger2 keeps 4/64. The per-position value fades toward `region`'s, but the
run E-value multiplies L positions, so for a run of L that holds all the region's agreeing
positions its factor is overlap^(alpha L / (L + alpha)), which levels off at overlap^alpha
rather than vanishing.

| chance match, hp_lehninger2 | run E-value, `region` | `region-length-scaled` | `region-scaled` |
|---|---|---|---|
| DSPP decoy against TBC1D10B | 7.5 | 3.9 | 1.7e-4 |
| elastin decoy against FMN2, extended region at FMN2 870 | 1.4 million | 1.4 million | 37,850 |

Both low-complexity decoys stay not significant at E <= 1 (at E <= 10, the cutoff of the
decoy figure above, DSPP's 3.9 would be called, as would its 7.5 under `region`), and a
short run in a large alphabet keeps most of the correction. That is where the searches of seanome/2024-kmerseek-analysis PR 234
(2,000 shuffled human proteins against yeast and mouse, and SCOPe40) found `region` most
too cautious: on SCOPe40 under protein20 it makes a 7-position run's E-value 2.3 times too
large. The exponent is a choice, not derived. On the larger databases above it is inside the rule in
16 of its 18 searches, the same count as `region-scaled`. Every proteome search is inside,
including mouse gbmr4 (1.63, where `region-scaled` gives 2.23) and mouse hsdm17 (0.87).
The two misses are hsdm17 on SCOPe40: 0.45 on the real queries and 0.36 on the shuffled
ones, where `region-scaled` gives 0.54 and 0.43. Its chance hits are spread over the
queries about as evenly as with `region-scaled`. Queries with 20 or more chance hits hold
at most 6% of them in every proteome search but mouse protein20 and mouse hsdm17, where
they hold 28% and 18% (30% and 24% with `region-scaled`)
(seanome/2024-kmerseek-analysis PR 234).
Tests `region_length_scaled_does_not_call_the_low_complexity_decoys` and
`region_length_scaled_runs_from_the_proteins_value_to_the_regions`.

## Finding what a search spends its time on

Set `KMERSEEK_PROFILE` to any value and `kmerseek search` prints, at the end, the seconds
and call count of each step to stderr as tab-separated lines starting with `profile`
(`grep ^profile`). Steps that run on several threads are summed over the threads. See
[docs/profiling/README.md](docs/profiling/README.md) for a Swiss-Prot run.

`--max-kmer-targets N` (off by default) calls a k-mer common when more than N targets
contain it, and reports a pair only if it shares at least one k-mer that is not common.
Common k-mers still count towards `--min-shared-kmers`. On Swiss-Prot it did not pay; the
profiling page has the numbers.

## Visualizing hits

`scripts/visualize_hits.py` renders a per-gene PNG+SVG pair showing every hit
mapped onto the query protein: a full-length bar, each matched target's *actual*
matched regions positioned to scale (stacked into lanes when hits overlap, numbered
inside each box -- never floating text that can collide with a neighbor), and the
query / encoded-alphabet / target alignment printed beneath each hit, with every
region of a multi-region hit shown individually (not just one representative).
Each hit's containment, Jaccard, fold-enrichment and lowest region E-value are printed
alongside it, and `--max-hits` keeps the targets with the lowest E-values. Categorical colors always come from a built-in matplotlib qualitative colormap,
sized to how many distinct targets there are (Set2 for up to 8, tab10 up to 10,
Set3 up to 12, tab20 beyond that) -- the alignment block's title is colored to
match its box. Example, `ced9.fasta` searched against a 25-protein BCL2-family
database (`hp_lehninger2`, k=17, every hit shown):

![Example hit visualization for CED9_CAEEL](docs/images/ced9_hits_example.png)

([SVG version](docs/images/ced9_hits_example.svg) -- sequence text stays selectable/copyable)

```bash
kmerseek search -q ced9.fasta -t bcl2_family.rocksdb -o results.csv \
    --alphabet hp_lehninger2 --ksize 17

python scripts/visualize_hits.py \
    --csv results.csv \
    --query-fasta ced9.fasta \
    --output-dir hits_png/
```

Use a `--ksize` of at least 12. Shorter k-mers under a reduced alphabet produce so many
overlapping sliding-window matches that the hit track becomes a wall of fragments.

`--query-fasta` supplies the full-length protein for the top bar and must be the
same FASTA used as the search query. Omit `--query-name` to render one PNG+SVG pair
per query found in the CSV. `--min-containment` and `--max-hits` are off by default
(every hit, for every target, is drawn); `--max-hits N` caps the figure to the top N
*distinct targets* by lowest region E-value, lowest first (all of a kept
target's hit spans are still shown, so one heavily-fragmented target can't crowd out
the others) -- use it to tame proteome-scale searches where a gene can have dozens of
distinct hits. See
`python scripts/visualize_hits.py --help` for all options.

## Visualizing one pair of sequences

`kmerseek pair` compares one query sequence with one target sequence at a chosen
alphabet and k-mer size and writes JSON listing every shared k-mer with its position in
both sequences, plus the matched regions those k-mers chain into (the same regions
`search` reports). `scripts/visualize_pair.py` draws that JSON as a dot plot and one
alignment block per run of two or more consecutive shared k-mers:

- In the dot plot each protein is a line with boxes for its domains along its axis, and
  each domain's span is shaded across the plot, so a run sits in a named cell such as
  "Bcl-2 x Bcl-2" without reading coordinates. Runs are numbered diagonal segments;
  lone shared k-mers are dots.
- Each alignment block, longest run first and numbered to match, is the BLAST layout:
  query row, identical residues written between the rows, target row, 1-based
  coordinates at both ends, residue boxes coloured hydrophobic or polar. The header
  gives the two regions, the length, the identical residues and how many residues are
  polar (a low-complexity flag; 1 of 14 is an all-hydrophobic run).

Example, human BCL-2 against C. elegans CED-9 at `hp_lehninger2`, k=12, with both
proteins' Pfam domains. Run 1 is the BH1 motif inside the Bcl-2 domain of both: 5/19
residues identical, 19/19 the same hydrophobic/polar class.

![Shared k-mers between BCL2_HUMAN and CED9_CAEEL](docs/images/bcl2_vs_ced9_pair_example.png)

([SVG version](docs/images/bcl2_vs_ced9_pair_example.svg))

```bash
kmerseek pair -q tests/testdata/fasta/bcl2.fasta -t tests/testdata/fasta/ced9.fasta \
    --alphabet hp --ksize 12 -o bcl2_vs_ced9.json

python scripts/visualize_pair.py --pair bcl2_vs_ced9.json --output-dir pair_png/ \
    --domains scripts/testdata/bcl2_ced9_pfam_domains.tsv --html
```

The first record of each FASTA is used unless `--query-name` / `--target-name` names
another by its header or its first token (`sp|P10415|BCL2_HUMAN`). `--domains` takes
one or more Pfam-style tables (TSV, CSV or parquet) with a protein column (`accession`,
`protein` or `name`), `domain_start`/`domain_end` or `start`/`end` (1-based inclusive)
and a `name`, `pfam_name` or `pfam_id` column; proteins match by full header, first
token or UniProt accession, so the `*_pfam_domains.parquet` tables built from
Pfam-A.regions work as they are. `--flank N` shows N residues either side of each run
and switches the middle line to BLAST's: the letter where identical, `:` where only the
class agrees. `--html` also writes the pair as a one-row page of the search report
(same template, the row open): hover a single for its k-mer, click a run's number to
jump to its alignment, copy the runs as FASTA or the dot plot as SVG. Under the row sit
both full sequences, coloured by class, each run underlined in the shade of its bar; a
run hovered in the plot, in its alignment or in the sequences lights up in all three.
The ruler at the top counts shared k-mers over each query residue (every k-mer covers k
residues), dark for k-mers of runs with 5 or more identical residues. CED-9 against
BCL-2 is one dark peak at BH1 out of 27 shared 12-mers. CED-9 against reticulon-3, a
composition hit, is 100 shared 12-mers in 22 runs spread over a 1032-residue protein
([examples](https://seanome.github.io/kmerseek/)).

Every lone shared k-mer is also written to the JSON as a region exactly k residues
long; the figure draws those as singles and gives alignments only to runs.

Identities are counted on the run's own diagonal, with no gaps. An exact run in the
reduced alphabet can sit a few residues off the true alignment (MCL-1's BH1 run reads 1
identical residue with BCL-2 on its diagonal, though NWGR is in both), so a low count
on a run says the run is not the alignment, not that the proteins are unrelated.

`--structures DIR` draws USalign's residue pairs across the dot plot: with USalign or
TM-align on `PATH` (or `--aligner`), the two proteins' AlphaFold or PDB files in that
directory (`AF-{accession}-F1-model_v*.cif`, `{accession}.pdb`) are superposed, every
residue pair USalign reports is drawn as a thin line (solid where USalign marks the pair
close, dotted otherwise), and each run's header says whether it lies on those pairs. For
BCL-2 against CED-9, run 1 (BH1) is on them and run 3, 9 residues off run 1's diagonal,
is 4 residues off; only one of the two can be real, and the structures say which.

## Visualizing a whole search

`scripts/visualize_search.py` turns `kmerseek search` output into one HTML report per
query. The query is the shared axis: it is drawn once at the top as a line with its
domains, under a histogram of how many database entries have a run over each residue
(light for any run, dark for a run with 5 or more identical residues). That histogram
is the noise map: a low-complexity stretch is covered by unrelated proteins whose
Ala/Pro/Gly runs match it letter for letter, so a run there is discounted at a glance
and a run in BH1 is not.

Below it, one row per protein with the numbers in the row (length, runs, longest run,
identical residues in it, shared k-mers, the ranking statistic) and every run drawn as
a bar at its query coordinates, shaded by its share of identical residues; overlapping
runs stack in lanes. Database entries of one gene fold into one row, so a family search
is not a list of TrEMBL copies of the query. Click a row and the pair view above opens
underneath it. The page filters rows by name, identical residues, the statistic,
Swiss-Prot status, fragments and the query domain a run falls in; the Download menu
gives the rows and runs as TSV, the runs as FASTA, the overview as SVG or PNG and the
data as JSON.

Example, CED-9 searched against the 25 BCL-2-like proteins in `tests/testdata/fasta`
at `hp_lehninger2`, k=15, with Pfam domains:
[docs/examples/ced9_kmerseek_hits_example.html](https://htmlpreview.github.io/?https://github.com/seanome/kmerseek/blob/main/docs/examples/ced9_kmerseek_hits_example.html).
The index is built with `--ka-queries 0`, so the search is exact: each region is a run of
shared 15-mers, and its E-value is the run E-value times the step factor. At the default
`--max-evalue 10` the search writes 8 of the 25, 4 of them with a Pfam Bcl-2 domain. The
three ranked first, RTN3, BNIP2 and FBX10, have none: in an exact search a region's E-value
depends only on how long its run is and on Pr(same), not on whether the residues are
identical, so a long run ranks above a shorter one in a shared domain. BCL-xL (B2CL1) ranks 5th at E = 4.0
and BCL-2 6th at E = 4.5. Both are matched inside both proteins' Bcl-2 domains, over the
BH1 motif: CED-9 163-181 against BCL-2 139-157. This is the usual BH1 alignment, which
pairs CED-9's SYGR with BCL-2's NWGR:

```
CED-9 163  QCPMSYGRLIGLISFGGFV  181
   HP      pphhphhphhhhhphhhhh
           |||||||||||||||||||   19 of 19 HP letters the same; 5 of 19 residues identical
   HP      pphhphhphhhhhphhhhh
BCL-2 139  RDGVNWGRIVAFFEFGGVM  157
```

BAK's best region (CED-9 243-261)
and BCL2L13's (CED-9 222-238) lie outside CED-9's Bcl-2 domain, residues 116-221. The
page was made without `--structures`, so its TM-score column is empty.

![The CED-9 example page: 8 targets ranked by lowest region E-value, with where each target's runs land on CED-9](docs/images/ced9_kmerseek_hits_example_page.png)

The commands, on files in this repository:

```bash
kmerseek index -i tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz \
    --alphabet hp --ksize 15 --ka-queries 0 -o bcl2_25.rocksdb
kmerseek search -q tests/testdata/fasta/ced9.fasta -t bcl2_25.rocksdb -o results.csv \
    --alphabet hp --ksize 15

python scripts/visualize_search.py --csv results.csv \
    --query-fasta tests/testdata/fasta/ced9.fasta \
    --target-fasta tests/testdata/fasta/bcl2_first25_uniprotkb_accession_O43236_OR_accession_2025_02_06.fasta.gz \
    --output-dir report/ \
    --domains scripts/testdata/bcl2_25_pfam_domains.tsv scripts/testdata/bcl2_ced9_pfam_domains.tsv
```

`--structures DIR` adds a TM-score column and USalign's residue pairs to each row's dot
plot.

Rows are ordered by each target's lowest `region_evalue`; the column headers also sort by percent identity of the longest run, run length, run count and shared k-mers. The pair view needs every shared k-mer, which the
CSV does not carry, so the script runs `kmerseek pair` once per row (1.3 s for 40
rows) on sequences from the two FASTA files; `--target-fasta` is the FASTA the index
was built from. `--max-rows` caps each query (default 100), `--max-runs-shown` caps the
alignments per opened row (default 10, longest first), `--solid-identical` sets how
many identical residues a run needs to count in the histogram's dark area (default 5).
The page is `scripts/kmerseek_hits_template.html` with its title and data tokens
filled; everything on it is drawn by the template's own script from that data.

## Alphabets

Pick one with `--alphabet` (`-a`). An alphabet is a partition of the 20 amino acids into
classes, applied to each residue before k-mers are extracted. Every name ends in the
number of classes, so a filename or a results CSV says how much reduction happened. The
partitions live in `src/rust/alphabets.rs`.

| Alphabet | Classes | Clusters | Source |
|---|:---:|---|---|
| `hp_lehninger2` | 2 | `AFGILMPVWY` `CDEHKNQRST` | Lehninger; also sourmash's `hp` |
| `hp_thomas_dill2` | 2 | `ACFILMVWY` `DEGHKNPQRST` | Thomas & Dill 1996 |
| `hp_kyte_doolittle2` | 2 | `ACFILMV` `DEGHKNPQRSTWY` | Kyte & Doolittle 1982, split at hydropathy > 0 |
| `hp_thomas_dill_no_c2` | 2 | `AFILMVWY` `CDEGHKNPQRST` | Thomas-Dill with C moved to polar |
| `hp_lehninger_c_nonpolar2` | 2 | `ACFGILMPVWY` `DEHKNQRST` | Lehninger with C moved to hydrophobic |
| `hp_pbotc_1st_ed2` | 2 | `ACFILMPVWY` `DEGHKNQRST` | Physical Biology of the Cell, 1st ed |
| `hp_lehninger_hpc3` | 3 | `AFGILMPVWY` `DEHKNQRST` `C` | Lehninger with C in a class of its own |
| `hp_pbotc_1st_ed_hpc3` | 3 | `AFILMPVWY` `DEGHKNQRST` `C` | PBotC 1st ed with C in a class of its own; `cys_hp3` for short |
| `cys2` | 2 | `C` `ADEFGHIKLMNPQRSTVWY` | Cysteine against everything else; a k-mer records only the cysteine spacing. Not a hydrophobicity scheme. Leave `--remove-low-complexity` off: every window without a cysteine encodes to one repeated letter, and removal drops them all |
| `gbmr4` | 4 | `ADKERNTSQ` `YFLIVMCWH` `G` `P` | Solis & Rackovsky 2000 |
| `polarity4` | 4 | `GAVLIFWMP` `STCYNQ` `DE` `HKR` | Ball, Hill & Scott 2014 |
| `aro_hyd_chg_pol4` | 4 | `FWY` `AILMV` `DEKR` `SCGHNPQT` | Aromatic residues kept apart, for phase-separating regions (Martin et al. 2020) |
| `aro_hyd_arg_chg_pol5` | 5 | `FWY` `AILMV` `R` `DEK` `SCGHNPQT` | `aro_hyd_chg_pol4` with arginine apart (Wang et al. 2018) |
| `wwmj5` | 5 | `CMFILVWY` `ATH` `GP` `DE` `SNQRK` | Wang & Wang 1999 |
| `dayhoff6` | 6 | `C` `AGPST` `DENQ` `HKR` `ILMV` `FWY` | Dayhoff; also sourmash's `dayhoff` |
| `gbmr7` | 7 | `DN` `AEFIKLMQRVWY` `CH` `T` `S` `G` `P` | Solis & Rackovsky 2000 |
| `funcgroups8` | 8 | `GVALI` `ST` `CM` `FY` `WHP` `NQ` `DE` `KR` | Jain, Jain & Jain 2014 |
| `sdm12` | 12 | `A` `D` `KER` `N` `TSQ` `YF` `LIVM` `C` `W` `H` `G` `P` | Prlic et al. 2000 |
| `mmseqs12` | 12 | `AST` `LM` `IV` `KR` `EQ` `ND` `FY` `C` `G` `H` `P` `W` | Steinegger & Soding 2018 |
| `wass14` | 14 | `WM` `DI` `P` `C` `AV` `K` `T` `RE` `G` `L` `Y` `SH` `F` `NQ` | Ieremie et al. 2024 |
| `hsdm17` | 17 | `A` `D` `KE` `R` `N` `T` `S` `Q` `Y` `F` `LIV` `M` `C` `W` `H` `G` `P` | Prlic et al. 2000 |
| `uniprot18` | 18 | `A` `R` `N` `D` `C` `Q` `EP` `G` `HL` `I` `K` `M` `F` `S` `T` `W` `Y` `V` | Ieremie et al. 2024 |
| `massspec18` | 18 | `A` `C` `D` `E` `F` `G` `H` `IL` `QK` `M` `N` `P` `R` `S` `T` `V` `W` `Y` | the pairs mass spectrometry cannot tell apart, merged |
| `protein20` | 20 | each residue its own class | no reduction |

`massspec18` is for peptides read by mass spectrometry, which cannot tell I from L (same
mass) and often not Q from K (0.036 Da apart). A peptide read with either letter of a pair
encodes the same:

![The 20 residues under protein20, massspec18 and uniprot18, and an albumin peptide with K28 read as Q](docs/images/massspec18_classes.png)

(`scripts/plot_massspec18_classes.py` draws it.)

Clusters are listed in the order their classes are numbered. The `hp_` alphabets write
their classes as `h` and `p`, and the two three-class alphabets add `c` for cysteine.
Every other alphabet writes a class as its first residue in lowercase, so an
SDM12-encoded sequence shows the `LIVM` class as `l` and can be read against the source
residues directly.

![The 20 amino acids in aro_hyd_chg_pol4 (top) and hp_pbotc_1st_ed2 (bottom)](docs/images/aro_hyd_chg_pol4_vs_hp_pbotc_1st_ed2.png)

Each square is one amino acid, coloured by its class in `aro_hyd_chg_pol4` (top) and in
the two-letter `hp_pbotc_1st_ed2` (bottom). F, W and Y get a class of their own instead of
sharing `h` with A, I, L, M and V; C and P move from hydrophobic to polar.
`aro_hyd_arg_chg_pol5` is the same with R split out of the charged class.

The two- and three-class alphabets share an `hp_` prefix because they differ only on
borderline residues, which keeps a sweep easy to write and to grep. The rest use the
names their papers use, digit included, so `sdm12` and `gbmr4` can be looked up.
`polarity4` and `funcgroups8` have no name in their source and are named for what they
group on.

### The HP family

`AFILMV` is hydrophobic and `DEHKNQRST` is polar in every scheme, which a test pins.
The schemes differ only on C, G, P, W and Y, so they answer the same question about a
residue and disagree about five borderline cases.

Cysteine is the one they disagree about most, because its thiol side chain is nonpolar
but its disulfide bonding is a chemistry of its own. `hp_lehninger_c_nonpolar2` folds it
into `h`; `hp_lehninger_hpc3` and `hp_pbotc_1st_ed_hpc3` give it a third class instead,
each keeping its own split for the other 19 residues.

`hp_pbotc_1st_ed_hpc3` takes `cys_hp3` as a shorter name on the command line. It carries
the cysteine positions and the hydrophobic/polar pattern of the stretches between them at
the same time, which `cys2` drops and the two-class alphabets blur. On omega-conotoxin
MVIIA (P05484) the three readings are:

```
residues  C K G K G A K C S R L M Y D C C T G S C R S G K C
cys2      c x x x x x x c x x x x x x c c x x x c x x x x c
cys_hp3   c p p p p h p c p p h h h p c c p p p c p p p p c
pbotc2    h p p p p h p h p p h h h p h h p p p h p p p p h
```

`cys_hp3` is `hp_pbotc_1st_ed_hpc3` and `pbotc2` is `hp_pbotc_1st_ed2`. In `cys2` the `x`
stands for any residue that is not cysteine.

What each reading keeps is easier to judge on two peptides than on one. Conopeptide Mi020
(*Conus miles*, a cone snail, ConoServer P06751, the mature peptide ConoServer predicts
from UniProt precursor A0A0E3SVD5) and Mu/omega-theraphotoxin-Pmu1a (*Pterinochilus
murinus*, a baboon spider, UniProt P0DQZ2) are both 36 residues long and hold their six cysteines
in the same positions, the framework C-C-CC-C-C, although the animals are in different
phyla:

![Three readings of two toxins that share the C-C-CC-C-C cysteine framework](docs/images/cys_framework_encodings_conotoxin_P06751_spidertoxin_P0DQZ2.png)

([SVG version](docs/images/cys_framework_encodings_conotoxin_P06751_spidertoxin_P0DQZ2.svg),
drawn by `scripts/plot_cys_framework_encodings.py`)

Under `cys2` the two peptides encode to the same 36 symbols, so all 22 of their 15-residue
windows match and cys2 cannot tell them apart. Under `hp_pbotc_1st_ed_hpc3` and under
`hp_pbotc_1st_ed2` the same 25 of 36 positions agree and no window matches, so on this
pair the two read the peptides apart equally well. What the third class buys is that the
six cysteines stay visible: `hp_pbotc_1st_ed2` writes them as `h`, 6 of the 14 `h`
positions in the snail peptide and 6 of the 17 in the spider, so the framework cannot be
recovered from the encoded string.

### Choosing a class count

Peterson et al. (2009) benchmarked over 150 published clustering schemes against DALI
fold assignments and found that reduced alphabets beat the full 20-letter alphabet, with
the best results at 9-12 classes. GBMR4, SDM12 and HSDM17 were their top performers on
recall at 0.01 errors per query, AUC and mean pooled precision respectively. Each is a
refinement of the previous one: going from GBMR4 to SDM12 to HSDM17 only splits classes,
never moves a residue across an existing boundary
(`test_hsdm17_refines_sdm12_refines_gbmr4`).

Ieremie et al. (2024) reused those three and added five more when testing how alphabet
reduction affects protein language models. Rannon & Burstein (2026) added `funcgroups8`
and `polarity4`, and used the `mmseqs12` partition under its Linclust name: `funcgroups8`
gave over 1.5x input compression for 2.5-5.5% loss on enzyme and transporter
classification and the best solubility AUROC of the five alphabets they trained, and
`polarity4` had the lowest RMSE on stability regression. Those are language-model
results rather than search results, so they say which partitions are worth trying here,
not which will win. Where the papers overlap, their partitions are identical.

Two alphabets of the same size need not be related. `polarity4` keeps G and P with the
non-polar residues and splits acidic from basic, where `gbmr4` isolates G and P and pools
every charged residue into one class
(`test_gbmr4_and_polarity4_are_different_partitions`).

Class count and k-size trade off against each other, so a k that suits a 2-class alphabet
is usually too long for a finer one. Searching CED-9 against the 25-sequence BCL-2 test
file:

| Alphabet | k=10 targets / matched regions | k=5 targets / matched regions |
|---|---|---|
| `hp_lehninger2` | 21 / 1673 | none |
| `gbmr4` | 21 / 294 | 14 / 22234 |
| `polarity4` | 14 / 153 | 15 / 9884 |
| `funcgroups8` | 2 / 3 | 18 / 982 |
| `sdm12` | none | 17 / 110 |

At k=10, `gbmr4` finds the same 21 targets as `hp_lehninger2` in a fraction of the
matched regions, the selectivity gain Peterson et al. describe, while the finer
alphabets have almost nothing left. At k=5 that reverses.

### sourmash compatibility

sourmash calls an alphabet a moltype, and writes three of them. kmerseek reads all
three, storing each under the kmerseek name for the same alphabet:

| sourmash | kmerseek | hash function |
|---|---|---|
| `protein` | `protein20` | `Murmur64Protein` |
| `dayhoff` | `dayhoff6` | `Murmur64Dayhoff` |
| `hp` | `hp_lehninger2` | `Murmur64Hp` |

These three are the alphabets sourmash encodes itself, so kmerseek hands the sequence
straight to it rather than pre-encoding. A sketch or index carrying a sourmash name
therefore holds hashes kmerseek can read as-is, on the command line and from stored
index metadata:

```
Alphabet: HpLehninger (detected: hp)
Total matches: 21
```

### Amino acid disambiguation

Three letters stand for a pair of amino acids rather than a single one, because the
method that produced the sequence could not tell the pair apart. Asn and Gln deamidate to
Asp and Glu during acid hydrolysis, and Ile and Leu have the same mass:

| letter | name | stands for |
|---|---|---|
| `B` | Asx | `D` (Asp, aspartate) or `N` (Asn, asparagine) |
| `J` | Xle | `I` (Ile, isoleucine) or `L` (Leu, leucine) |
| `Z` | Glx | `E` (Glu, glutamate) or `Q` (Gln, glutamine) |

kmerseek indexes every k-mer covering one of these under both readings, so a query
holding either residue matches. It does not pick one: under `sdm12` and `hsdm17`, Asp and
Asn fall in different classes, so choosing `D` for a `B` would assert a residue the source
never had.

Whether disambiguating adds k-mers depends on the alphabet, because the two readings do
not always encode differently. Under `dayhoff6` Asp and Asn are both class `c`, and under
the HP tables both are polar, so the two readings of a window produce the same encoded
k-mer and the same hash. Under `protein20`, `sdm12` and `hsdm17` they encode differently,
so the window yields two k-mers instead of one.

`PLANTANDANIMALGENBMES` is 21 residues with a `B` at index 17, so at k=5 it has 17
windows and four of them span the `B`. Those four, with both readings and what each
encodes to:

| window | residues | readings (`B` as `D`, `B` as `N`) | `dayhoff6` | `hp_lehninger2` |
|---|---|---|---|---|
| 13 | `LGENB` | `LGEND` `LGENN` | `ebccc` `ebccc` | `hhppp` `hhppp` |
| 14 | `GENBM` | `GENDM` `GENNM` | `bccce` `bccce` | `hppph` `hppph` |
| 15 | `ENBME` | `ENDME` `ENNME` | `cccec` `cccec` | `ppphp` `ppphp` |
| 16 | `NBMES` | `NDMES` `NNMES` | `ccecb` `ccecb` | `pphpp` `pphpp` |

Where each k-mer count comes from:

| alphabet | k-mers with `B` resolved to one residue | k-mers with `B` disambiguated |
|---|---|---|
| `protein20` | 17 | 21 |
| `sdm12` | 17 | 21 |
| `hsdm17` | 17 | 21 |
| `dayhoff6` | 17 | 17 |
| `hp_lehninger2` | 14 | 14 |

- `protein20`, `sdm12` and `hsdm17` keep `D` and `N` in different classes, so each of the
  four `B`-windows becomes two k-mers: 17 + 4 = 21.
- `dayhoff6` puts both in class `c`, so the four windows stay one k-mer each: 17.
- `hp_lehninger2` starts at 14 rather than 17, for a reason that has nothing to do with
  the `B`. With only two symbols, three pairs of ordinary windows already encode
  identically: `PLANT` and `ALGEN` are both `hhhpp`, `ANTAN` and `ANDAN` are both
  `hpphp`, `NTAND` and `NBMES` are both `pphpp`. Disambiguating adds none, so it stays
  at 14.

A k-mer is encoded first and disambiguated second, so only the residues the alphabet still
cannot tell apart expand: a k-mer carrying *n* of them becomes 2^*n* k-mers. Under every HP
alphabet, `dayhoff6`, `gbmr4`, `gbmr7` and `mmseqs12`, `B` and `Z` are not ambiguous at all
and cost nothing. Indexing every reading rather than a chosen subset keeps matching from
depending on which reading was kept. A matched region runs through an ambiguous residue in
the same way: the stored encoded sequence writes the residue as its class where the alphabet
merges the two readings and as the letter itself where it does not, and the letter agrees
with either class it stands for. A window sketched under several readings that both
sequences share would list the same (query, target) position once per reading, so the
region search keeps each position once. Without that, topi ribonuclease against itself at
`protein20` k=10 came back as 427 regions instead of one over all 124 residues
([figure](docs/images/topi_self_ambiguous_position_dedup.png),
drawn by `scripts/plot_ambiguous_position_dedup.py`).

Containment, its target-side counterpart and Jaccard count a window once however many
readings it was sketched under. A true homolog matches one reading per window, so counting
hashes would count the others as misses: topi pancreatic ribonuclease (P00659, 12 `B` and
10 `Z` in 124 residues) holds 541 hashes for 115 windows at k=10, and against goat
ribonuclease, which matches 105 of those windows, its containment could never pass
115/541. A sketch with no ambiguous residue keeps the containment sourmash reports.

The expansion is affordable because ambiguous residues are rare and stay sparse within any one
window. Swiss-Prot 2026_03 holds 525 of them, 276 `B` and 249 `Z` with no `J` anywhere,
across 146 of its 575_748 sequences. The densest window at any k up to 30, in Swiss-Prot and
among UniRef50 representatives alike, holds 9, so the worst single k-mer expands to 512
readings, and expansion grows the index by 0.0012% at k=4 and 0.034% at k=30. A k-mer
carrying more than 20 residues that are still ambiguous after encoding is dropped, which
bounds memory on a pathological input such as a long run of `B`. No real window comes near
it: the densest in Swiss-Prot, topi pancreatic ribonuclease (P00659, 22 ambiguous residues
in 124), holds 12 at k=43.

`U` (Sec, selenocysteine) and `O` (Pyl, pyrrolysine) are handled differently. They are
specific residues rather than ambiguities, so each takes its closest canonical analogue,
`C` and `K`, under a reduced alphabet. Under `protein20` they are kept as themselves.

## Using the Builder Pattern

The `ProteomeIndex` now supports a fluent Builder pattern:

```rust
use kmerseek::index::ProteomeIndex;

// Using the builder pattern
let index = ProteomeIndex::builder()
    .path("/path/to/database.db")
    .ksize(5)
    .scaled(1)
    .moltype("protein20")
    .build()?;

// With auto filename generation
let index = ProteomeIndex::builder()
    .path("/path/to/base")
    .ksize(5)
    .scaled(1)
    .moltype("protein20")
    .build_with_auto_filename()?;

// With raw sequence storage
let index = ProteomeIndex::builder()
    .path("/path/to/database.db")
    .ksize(5)
    .scaled(1)
    .moltype("protein20")
    .store_raw_sequences(true)
    .build()?;

// Dropping low-complexity (homopolymer) k-mers
let index = ProteomeIndex::builder()
    .path("/path/to/database.db")
    .ksize(5)
    .scaled(1)
    .moltype("hp_lehninger2")
    .remove_low_complexity(true)
    .build()?;
```

You can also use convenience methods:

```rust
// Create a new index
let index = ProteomeIndex::new_simple(
    "/path/to/database.db",
    5,        // k-mer size
    1,        // scaled
    "protein", // molecular type
    false,    // don't store raw sequences
)?;

// With auto filename generation
let index = ProteomeIndex::new_with_auto_filename_simple(
    "/path/to/data.fasta",
    5,        // k-mer size
    1,        // scaled
    "protein", // molecular type
    false,    // don't store raw sequences
)?;
```

Run the builder pattern demo:

```bash
cargo run --example builder_pattern_demo
```
