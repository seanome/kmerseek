# Do the E-values promise the right number of chance pairs?

These scripts search shuffled, random and reversed proteins, where every hit is chance, and divide
the pairs found by the pairs the E-values promise. 1 is right. Above 1 means the E-values are too
low, so a chance hit looks better than it is.

| File | What it does |
|---|---|
| `make_queries.py` | every 8th protein of a proteome, then shuffled, random and reversed copies, and a random database |
| `found_over_expected.py` | pairs found over pairs expected at E <= 10, 1 and 0.1, for all queries and for four query lengths |
| `setup.sbatch` | makes the query sets and builds kmerseek at one commit |
| `run_checks.sbatch` | nine searches for one kmerseek binary and one kmerseek setting |
| `alphabets.tsv` | the k-mer size each alphabet is measured at |
| `list_alphabets.sh` | K, r_database and where they came from, for every alphabet on both proteomes |
| `closed_form_control.sbatch`, `closed_form_control.py` | does the closed-form K promise the right number of random pairs at each raw score? |
| `run_matrix.sbatch` | `run_checks.sbatch` for several alphabets and `--ka-constants` options |
| `make_tables.py` | table1.tsv and why.tsv: the readings of every alphabet and option |
| `make_alphabet_tables.py` | table2 and table3: what each alphabet uses, and the control |
| `make_correction_tables.py` | table4 and table5: `--scaled` and k=5, and the closed form without and with its factor for whole raw scores |
| `plot_readings.py` | the figure in docs/evalue.md, from why.tsv |

Tables and figures list the alphabets in the order of `alphabet_order.py`,
whatever the order in `alphabets.tsv` or in `--chosen`.

The k-mer size of each alphabet in `alphabets.tsv` is the smallest k at which some possible k-mer is
absent from UniRef50. `hp_lehninger2` is also measured at 19 and 23, the same size for the human
proteome and for Swiss-Prot.

The jobs run on Sherlock. The first gbmr4 and HP jobs show the time to ask for: `sacct -j <job>`.

## Run

```bash
SHARED=$SCRATCH/evalue_check/shared
mkdir -p $SHARED/scripts $SHARED/uniprot
cp scripts/evalue_check/* $SHARED/scripts/     # and the four UniProt files below into uniprot/
SHARED=$SHARED REPO=<kmerseek clone> COMMIT=<commit> NAME=new sbatch $SHARED/scripts/setup.sbatch

export BIN=$SHARED/bin/kmerseek.new SHARED SCRIPTS=$SHARED/scripts N_TASKS=4
export ALPHABETS="protein20 sdm12" OPTIONS="fitted closed-form"
ROOT=$SCRATCH/readings/ecoli DATABASES="ecoli ecoli.random_db" \
    sbatch --array=0-3 $SCRIPTS/run_matrix.sbatch
ROOT=$SCRATCH/readings/yeast DATABASES="yeast yeast.random_db" \
    sbatch --array=0-3 $SCRIPTS/run_matrix.sbatch
```

`make_tables.py --root` is the folder that holds `ecoli/` and `yeast/`. For its `--before`, build a
second binary with `NAME=before` and run it with `OPTIONS=default`. For `hp_lehninger2` at another
k-mer size, write `hp_lehninger2_k19` in `ALPHABETS`.

`make_correction_tables.py --root` takes the same folder. The runs for its `--scaled` and `--k5`:

```bash
for option in fitted closed-form; do
    for s in 1 5 10; do for m in 1 2; do
        OUT=$SCRATCH/readings_scaled/s$s.$option.m$m ALPHABET=protein20 KSIZE=5 DATABASES=ecoli \
            INDEX_ARGS="--ka-constants $option --scaled $s" SEARCH_ARGS="--min-shared-kmers $m" \
            sbatch $SCRIPTS/run_checks.sbatch
    done; done
    for db in ecoli yeast; do
        OUT=$SCRATCH/readings_k5/$db/massspec18.$option ALPHABET=massspec18 KSIZE=5 \
            DATABASES="$db $db.random_db" INDEX_ARGS="--ka-constants $option" \
            sbatch $SCRIPTS/run_checks.sbatch
    done
done
```

## Data

Two UniProt reference proteomes, release 2026_04, one sequence per protein: E. coli K-12
(UP000000625, 4,403 proteins) and yeast (UP000002311, 6,067). Fetch one file at a time, because
UniProt refuses several at once:

```bash
F=accession,length,xref_pfam,xref_interpro,xref_panther,xref_eggnog,xref_orthodb,ft_transmem
U="https://rest.uniprot.org/uniprotkb/stream?query=proteome"
curl -sSf "$U:UP000000625&format=fasta" -o ecoli.fasta
curl -sSf "$U:UP000000625&format=tsv&fields=$F" -o ecoli.labels.tsv
curl -sSf "$U:UP000002311&format=fasta" -o yeast.fasta
curl -sSf "$U:UP000002311&format=tsv&fields=$F" -o yeast.labels.tsv
```

UniProt no longer lists KEGG Orthology, so two proteins count as annotated alike when they share a
Pfam, InterPro, PANTHER, eggNOG or OrthoDB identifier.

Choose a calibration with E. coli as the database. Then check it once on yeast.
