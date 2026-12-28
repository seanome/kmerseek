# Do the E-values promise the right number of chance pairs?

These scripts search shuffled, random, reversed and real proteins, and divide the pairs found by the
pairs the E-values promise. Every hit of a shuffled or random protein is chance, so 1 is right there.
A reversed protein can still match relatives of its source, because a stretch of hydrophobic or
polar residues reads much the same back to front, so its count can hold a few real matches. Above 1 means the E-values are too
low, so a chance hit looks better than it is.

| File | What it does |
|---|---|
| `make_queries.py` | every 8th protein of a proteome, then shuffled, random and reversed copies, and a random database |
| `found_over_expected.py` | pairs found over pairs expected at E <= 10, 1 and 0.1, for all queries and for four query lengths |
| `min_shared_kmers_tables.py` | tables of E-values fitted on pairs sharing 1 and 2 k-mers (`--ka-min-shared-kmers`), from the folders `run_checks.sbatch` writes |
| `plot_min_shared_kmers.py` | figure of the same comparison, one row per alphabet and k |
| `ka_queries_tables.py` | tables of E-values fitted on 200 and on 1,000 proteins (`--ka-queries`), three draws each, from the same kind of folders |
| `plot_ka_queries.py` | figure of that comparison, from those tables |
| `plot_fit.py` | the counts a fit was read from and its line, one panel per `--ka-survival-out` file |
| `setup.sbatch` | builds kmerseek at one commit, and the first time makes the query sets |
| `run_checks.sbatch` | nine searches for one kmerseek binary and one kmerseek setting |

The jobs run on Sherlock. The first gbmr4 and HP jobs show the time to ask for: `sacct -j <job>`.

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
