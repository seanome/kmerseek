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
| `cut_pieces.py`, `cut_pieces.sbatch` | the same shuffled proteins searched whole and in 100-residue pieces |
| `area_tables.py` | tables of `run_checks.sbatch` runs for each `--ka-area`, and which one the rule picks |
| `plot_area_tables.py` | the `ka_area` figures of `docs/evalue.md`, drawn from those tables; the BCL-2 one from `docs/ka_area/bcl2_places.csv` |

The jobs run on Sherlock, from one folder, `SHARED`: copy this folder to `SHARED/scripts` and the
downloads below to `SHARED/uniprot`, then submit `setup.sbatch`, which adds the query sets, the
kmerseek binary and screed. For `area_tables.py`, submit one `run_checks.sbatch` job per database, as
that script's first lines say.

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
