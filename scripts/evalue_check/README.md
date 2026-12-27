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
| `fit_stability.sbatch` | fits one kmerseek setting on four draws of calibration proteins, before and after a change |
| `fit_stability_table.py` | tables of those fits, of how often the two halves disagree, of how far apart the E-values of the four draws are, and of two `run_checks.sbatch` folders side by side |
| `fit_window.py` | the same fits read again from their counts: at the same scores for every draw, on random halves, and from the score of one matching k-mer up |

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
