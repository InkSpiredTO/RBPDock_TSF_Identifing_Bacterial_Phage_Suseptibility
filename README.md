# RBPDock

## ✅ Requirements
#### Install dependencies via requirements.txt:
```sh
pip install -r requirements.txt
```

#### Download the required csv:
```sh
python download_phage_csv.py
```

The default output is `phagedive_ecoli_phages.csv`. Records are filtered to Escherichia coli hosts and include Type cycle, Type phage, Morphotype, Plaque Description, and FASTA sequence data in the `Phage sequences` column. 
Phages for which no sequence can be retrieved are omitted. `excluded_phages.txt` contains the number of excluded phages as well as their names.

#### Download the required csv (Alternatives):
```sh
python download_phage_csv.py --output results.csv --excluded-output excluded_phages.txt  # do not create the excluded_phages.txt file
```
```sh
python download_phage_csv.py --limit 10  # process only 10 matching rows
```

## 🏁 Run

