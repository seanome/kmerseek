# Do the E-values promise the right number of chance pairs?

These scripts search shuffled, random and reversed proteins, where every hit is chance, and divide
the pairs found by the pairs the E-values promise. 1 is right. Above 1 means the E-values are too
low, so a chance hit looks better than it is.

The pairs are counted after kmerseek's `--min-shared-kmers` filter, which is 2 by default. A pair
that shares one k-mer is dropped whatever its E-value, so the ratio can be lower than the E-values
alone would give. `SEARCH_ARGS="--min-shared-kmers 1"` for `run_checks.sbatch` removes this filter.

| File | What it does |
|---|---|
| `make_queries.py` | every 8th protein of a proteome, then shuffled, random and reversed copies, and a random database |
| `found_over_expected.py` | pairs found over pairs expected at E <= 10, 1 and 0.1, for all queries and for four query lengths |
| `setup.sbatch` | makes the query sets and builds kmerseek at one commit |
| `run_checks.sbatch` | nine searches for one kmerseek binary and one kmerseek setting |

The jobs run on Sherlock. The first gbmr4 and HP jobs show the time to ask for: `sacct -j <job>`.

## Before the first job

`SHARED` is one folder that both jobs read. The jobs run the Python scripts from
`$SHARED/scripts`, so copy them there first, from the root of the kmerseek clone:

```bash
mkdir -p "$SHARED/scripts" "$SHARED/uniprot"
cp scripts/evalue_check/*.py "$SHARED/scripts/"
```

Copy them again after changing a script. The four files under Data go in `$SHARED/uniprot`.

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
