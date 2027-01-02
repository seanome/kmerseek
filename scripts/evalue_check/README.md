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
| `alphabet_order.py` | the one order in which every figure and ranked table shows the alphabets |
| `choose_settings.py` | ranks the settings of each alphabet by how close they are to 1, with at most 2 of 40 readings above 1.25 |
| `choose_per_ksize.py` | the same ranking at each k-mer size, and one joined score table |
| `plot_per_ksize.py` | draws the best setting of each alphabet at each k-mer size |
| `plot_formula_vs_fitted.py` | draws K from the formula beside K fitted, for all 12 settings of every alphabet |

The jobs run on Sherlock. The first gbmr4 and HP jobs show the time to ask for: `sacct -j <job>`.

## E. coli against yeast, whole proteomes

`submit_ecoli_yeast.sh` runs the one check on yeast. Each alphabet is searched at its minimum k, the
smallest k at which some possible k-mer is missing from human (column `human` of
[`nullomer_ksizes.tsv`](../../docs/evalue_check/nullomer_ksizes.tsv)), with the best passing setting
at that k ([`ecoli_yeast_settings.tsv`](../../docs/evalue_check/ecoli_yeast_settings.tsv), 18
alphabets). gbmr4, polarity4 and the two three-letter alphabets have no passing setting there, gbmr7
has no score and cys2 is not run.

The rule, written before any of these searches ran: a setting passes when at most 1 of its 30
readings with yeast as the database is above 1.25. The queries are random, shuffled and reversed
E. coli proteins, so every match is chance. Real proteins are searched in both directions and
reported beside that: pairs that share no annotation, and the share of related pairs found before
one unrelated pair per query, for kmerseek, MMseqs2 and DIAMOND. They do not decide, because a pair
without a shared annotation can still be related. `ecoli_yeast.py` writes the three tables.
Time limits are six times what the same setting took on E. coli alone, and at least 90 minutes.

`run_ecoli_yeast_protein20.sbatch` repeats the test for protein20 at k = 5, 6 and 7 with the setting used
at k = 4. That setting passes at k = 6 on E. coli too; 5 and 7 were not scored there.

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

`docs/evalue_check/chosen_settings_uniref50_k.tsv` ranks 160 of the 180 settings of its 15
alphabets. `missing_settings_uniref50_k.tsv` lists the other 20. "not finished" means the searches
had not finished when the scores were made. "not recorded" means the repository does not say
whether the searches had not finished or K could not be fitted. `run_at_each_score.sbatch` prints the reason to its job log only.
