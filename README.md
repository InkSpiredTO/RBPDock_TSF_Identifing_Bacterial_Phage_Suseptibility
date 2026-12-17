# RBPDock

## Download E. coli phages from PhageDive

Install dependencies and run:

```sh
pip install -r requirements.txt
python main.py
```

The default output is `phagedive_ecoli_phages.csv`. Records are filtered to
Escherichia coli hosts and include Type cycle, Type phage, Morphotype, Plaque
Description, and FASTA sequence data in the `Phage sequences` column. Phages
for which no sequence can be retrieved are omitted. `excluded_phages.txt`
contains the excluded count and names.

Useful options:

```sh
python main.py --output results.csv --excluded-output excluded_phages.txt
python main.py --limit 10  # process only 10 matching rows
```
