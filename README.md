# RBPDock

<p align="center">
  <a href="#how-it-works"><img alt="⚙️ How it works" src="https://img.shields.io/badge/HOW%20IT%20WORKS-14213D?style=for-the-badge"></a>
  <a href="#current-status"><img alt="🌸 Current status" src="https://img.shields.io/badge/CURRENT%20STATUS-7B2CBF?style=for-the-badge"></a>
  <a href="#requirements"><img alt="✅ Requirements" src="https://img.shields.io/badge/REQUIREMENTS-F2A7C6?style=for-the-badge&labelColor=14213D"></a>
  <a href="#run"><img alt="🏁 Run" src="https://img.shields.io/badge/RUN-14213D?style=for-the-badge"></a>
  <a href="#project-layout"><img alt="📋 Project layout" src="https://img.shields.io/badge/PROJECT%20LAYOUT-7B2CBF?style=for-the-badge"></a>
  <a href="#notes-and-limitations"><img alt="📝 Notes and limitations" src="https://img.shields.io/badge/NOTES%20AND%20LIMITATIONS-F2A7C6?style=for-the-badge&labelColor=14213D"></a>
</p>

This database will be provided with the code used to generate it.
Running the code to generate your own copy of database is not recommended due to it's lengthy runtime. However if it is desired to do so, instructions can be found below.

<a id="how-it-works"></a>
## ⚙️ How it works


<a id="current-status"></a>
## 🌸 Current status


<a id="requirements"></a>
## ✅ Requirements

> ⚠️ Install the requirements **only** if you want to generate your own copy of the dataset

### 1. Install dependencies via requirements.txt:
```sh
pip install -r requirements.txt
```

### 2. Download the required CSV files:
```sh
python 1_download_phage_csv.py
```

The default run writes two CSV files for Escherichia coli records:

- `phagedive_ecoli_phages.csv` contains the other record fields: ID, Name, Type cycle, Type phage, Morphotype, and Plaque Description.
- `phagedive_ecoli_phage_sequences.csv` contains only the `Phage sequences` column.

Both files keep the same retained-record order, so row N in each file describes the same phage. Records for which no sequence can be retrieved are omitted from both files. `excluded_phages.txt` contains the number of excluded phages and their names.

#### Download the required CSV files (alternatives):
```sh
python 1_download_phage_csv.py --output results_metadata.csv --sequences-output results_sequences.csv --excluded-output excluded_phages.txt
```
```sh
python 1_download_phage_csv.py --limit 10  # process only 10 matching rows
```

### 3. Use Pharokka-only bacteriophage annotation notebook

The Pharokka-only notebook is designed to run in a Conda-enabled local Jupyter environment:

1. Install Miniconda or Miniforge and Jupyter Notebook/Lab, and make sure `conda` is available on `PATH`:
   ```sh
   conda --version
   jupyter --version
   ```

2. Start Jupyter from the repository root so the notebook can find its input and output paths:
   ```sh
   jupyter lab
   ```
   Open `2_Pharokka-only bacteriophage annotation.ipynb` and select a Python Jupyter kernel (the Conda environments used by the notebook are managed by the notebook cells, rather than by `requirements.txt`).
3. Run the cells from top to bottom: create/verify `pharokka_env`, verify Pharokka, download `pharokka_db`, prepare FASTA files, and run Pharokka. The database download and full annotation runs can require substantial time and disk space.

For a single uploaded/selected FASTA, set `INPUT_FILE` in the final Pharokka run cell. Otherwise, the notebook uses `SEQUENCE_CSV` and the prepared FASTA manifest. Outputs are written under `output_pharokka` (or the configured output directory) and zipped beside it.

### 4. Filter the pharokka output file
```sh
python 3_pharokka_output_filter.py
```

<a id="run"></a>
## 🏁 Run

> ⚠️ Run the following code **only** if you want to generate your own copy of the dataset


<a id="project-layout"></a>
## 📋 Project layout

- `1_download_phage_csv.py` downloads and prepares the phage metadata and sequence CSV files.
- `2_Pharokka-only bacteriophage annotation.ipynb` prepares FASTA inputs and runs Pharokka.
- `3_pharokka_output_filter.py` filters Pharokka output for downstream use.
- `PhageRBPdetect_v4_inference.py` runs RBP detection inference.


<a id="notes-and-limitations"></a>
## 📝 Notes and limitations
