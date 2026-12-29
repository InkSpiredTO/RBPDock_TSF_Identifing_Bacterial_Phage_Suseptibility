# RBPDock

RBPDock collects Escherichia coli phage data, annotates phage proteins with
Pharokka, runs the 2025 fine-tuned PhageRBPdetect ESM-2 v4 model, and creates
a final candidate RBP table.

<p align="center">
  <a href="#how-it-works"><img alt="How it works" src="https://img.shields.io/badge/%E2%9A%99%EF%B8%8F%20HOW%20IT%20WORKS-14213D?style=for-the-badge"></a>
  <a href="#current-status"><img alt="Current status" src="https://img.shields.io/badge/%F0%9F%8C%B8%20CURRENT%20STATUS-7B2CBF?style=for-the-badge"></a>
  <a href="#requirements"><img alt="Requirements" src="https://img.shields.io/badge/%E2%9C%85%20REQUIREMENTS-F2A7C6?style=for-the-badge&labelColor=14213D"></a>
  <a href="#run"><img alt="Run" src="https://img.shields.io/badge/%F0%9F%8F%81%20RUN-14213D?style=for-the-badge"></a>
  <a href="#outputs"><img alt="Outputs" src="https://img.shields.io/badge/%F0%9F%93%A4%20OUTPUTS-7B2CBF?style=for-the-badge"></a>
  <a href="#project-layout"><img alt="Project layout" src="https://img.shields.io/badge/%F0%9F%93%8B%20PROJECT%20LAYOUT-F2A7C6?style=for-the-badge&labelColor=14213D"></a>
</p>

<a id="how-it-works"></a>
## ⚙️ How it works

The workflow has five stages:

1. Download Escherichia coli phage metadata and genome sequences from
   PhageDive.
2. Generate/verify prepared FASTA files and run Pharokka annotation.
3. Filter Pharokka output to selected protein categories and lengths, while
   preserving unfiltered copies.
4. Run the fine-tuned PhageRBPdetect v4 ESM-2 model against every
   `phanotate.faa` under `output_pharokka`.
5. Combine model predictions with Pharokka annotations and create a final
   candidate RBP CSV.

The model predictions and Pharokka annotations are combined using:

- `preds`: PhageRBPdetect v4 prediction.
- `preds_pharokka`: Pharokka-based RBP-domain annotation.
- `protein_consensus`: a combined four-state result:
  - `1`: both methods predict RBP
  - `2`: Pharokka predicts RBP and PhageRBPdetect predicts non-RBP
  - `3`: PhageRBPdetect predicts RBP and Pharokka predicts non-RBP
  - `4`: both methods predict non-RBP

<a id="current-status"></a>
## 🌸 Current status

The repository contains scripts for the complete local pipeline, but generating
the dataset from scratch is computationally intensive and requires substantial
storage and time.

The downloaded/generated data artifacts are omitted from Git. After running
the pipeline, the project creates:

- `phagedive_ecoli_phages.csv`
- `phagedive_ecoli_phage_sequences.csv`
- `phagedive_ecoli_fastas/` (generated)
- `output_pharokka/`
- `PhageRBPDetect_predictions.csv`
- `RBPs.csv`

These files/directories will not appear in a fresh GitHub clone until their
corresponding pipeline stages are run. `RBPdetect_v4_ESMfine/` and
`RBPdetect_v4_ESMfine.zip` are also excluded from Git and must be downloaded
or generated locally.

The model archive and extracted v4 model directory are intentionally not
tracked in Git. The script can download/extract the model or use an existing
local model directory.

<a id="requirements"></a>
## ✅ Requirements

### Python dependencies

Python 3.13 is recommended for the pinned Transformers stack. Python 3.14 is
not currently compatible with the pinned `tokenizers==0.20.3` build.

Create and activate an isolated environment:

```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Conda is an alternative:

```sh
conda create -n rbpdock python=3.13
conda activate rbpdock
python -m pip install -r requirements.txt
```

The main dependencies are Beautiful Soup, Requests, Biopython, pandas,
PyTorch, tqdm, Transformers 4.46.3, and safetensors.

### Pharokka

The Pharokka notebook requires Conda/Miniconda or Miniforge and Jupyter
Notebook/Lab. Conda environments used by the notebook are managed from the
notebook cells.

### PhageRBPdetect v4 model

The v4 model is a fine-tuned ESM-2 Hugging Face-compatible model distributed
as `RBPdetect_v4_ESMfine.zip` by the upstream project.

The script can download it automatically:

```sh
python 4_PhageRBPdetect_v4_inference.py --download-model
```

Alternatively, download and extract it manually so this directory exists:

```text
RBPdetect_v4_ESMfine/
```

The extracted directory must contain `config.json`, `model.safetensors`,
tokenizer files, and the supporting model metadata.

<a id="run"></a>
## 🏁 Run

Run the stages from the repository root.

### 1. Download PhageDive metadata and sequences

```sh
python 1_download_phage_csv.py
```

This creates:

- `phagedive_ecoli_phages.csv`: phage metadata.
- `phagedive_ecoli_phage_sequences.csv`: genome FASTA text in a single column.
- `excluded_phages.txt`: excluded records and names.

The metadata and sequence CSVs retain matching row order.

Optional examples:

```sh
python 1_download_phage_csv.py --limit 10
python 1_download_phage_csv.py \
  --output results_metadata.csv \
  --sequences-output results_sequences.csv \
  --excluded-output excluded_phages.txt
```

### 2. Prepare FASTA files and run Pharokka

Start Jupyter:

```sh
jupyter lab
```

Open `2_Pharokka-only bacteriophage annotation.ipynb` and run the cells from
top to bottom. The notebook creates/uses `pharokka_env`, prepares FASTA inputs,
and writes Pharokka results under `output_pharokka`.

The prepared FASTA manifest is `phagedive_ecoli_fasta_manifest.json`.

### 3. Filter Pharokka outputs

```sh
python 3_pharokka_output_filter.py
```

For every subdirectory under `output_pharokka`, this script:

- Keeps `tail` and `unknown function` rows with at least 100 amino acids.
- Renames the original TSV to
  `unfiltered_pharokka_cds_final_merged_output.tsv`.
- Creates a cleaned `pharokka_cds_final_merged_output.tsv`.
- Renames the original `phanotate.faa` to `unfiltered_phanotate.faa`.
- Creates a filtered `phanotate.faa` containing only protein sequences that
  correspond to retained TSV rows.

The script skips a sample when an unfiltered TSV or FASTA already exists.

### 4. Run PhageRBPdetect v4

Run recursively through every `output_pharokka/**/phanotate.faa`:

```sh
python 4_PhageRBPdetect_v4_inference.py
```

The script:

- Reuses a complete local v4 model directory.
- Downloads/extracts the model if `--download-model` is supplied.
- Resumes by reading existing prediction rows.
- Writes a single combined output:
  `PhageRBPDetect_predictions.csv`.
- Adds `phage id` from the PhageDive metadata/sequence mapping.
- Adds `preds_pharokka` from Pharokka's `annot` column.
- Adds `protein_consensus`.

Example overrides:

```sh
python 4_PhageRBPdetect_v4_inference.py \
  --batch-size 16 \
  --max-length 1024

python 4_PhageRBPdetect_v4_inference.py \
  --output-dir output_pharokka \
  --model-dir RBPdetect_v4_ESMfine \
  --output-csv PhageRBPDetect_predictions.csv
```

### 5. Create the final RBP candidate table

```sh
python 5_find_RBPs_sanity_checks.py
```

This removes rows with `protein_consensus == 4`, orders remaining rows by
the phage order in `phagedive_ecoli_phages.csv`, sorts proteins within each
phage, and writes `RBPs.csv`.

<a id="outputs"></a>
## 📤 Outputs

### `PhageRBPDetect_predictions.csv`

Columns:

- `phage id`
- `protein_name`
- `protein_sequence`
- `preds`
- `score`
- `preds_pharokka`
- `protein_consensus`

### `RBPs.csv`

Contains the prediction columns above, excluding rows where
`protein_consensus == 4`, and ordered to follow
`phagedive_ecoli_phages.csv`.

### Per-sample Pharokka files

Within each `output_pharokka/<sample>/` directory:

- `pharokka_cds_final_merged_output.tsv`
- `unfiltered_pharokka_cds_final_merged_output.tsv`
- `phanotate.faa`
- `unfiltered_phanotate.faa`

<a id="project-layout"></a>
## 📋 Project layout

- `1_download_phage_csv.py`: downloads PhageDive metadata and sequences.
- `2_Pharokka-only bacteriophage annotation.ipynb`: prepares FASTA inputs and
  runs Pharokka.
- `3_pharokka_output_filter.py`: filters and preserves Pharokka-derived TSV/FASTA
  outputs.
- `4_PhageRBPdetect_v4_inference.py`: runs and resumes v4 ESM-2 inference,
  combines predictions with Pharokka annotations, and writes the combined CSV.
- `5_find_RBPs_sanity_checks.py`: removes consensus-4 rows and creates
  `RBPs.csv`.
- `phagedive_ecoli_phages.csv`: generated/downloaded phage metadata.
- `phagedive_ecoli_phage_sequences.csv`: generated/downloaded source genome
  sequence text.
- `output_pharokka/`: generated per-phage Pharokka outputs.
- `RBPdetect_v4_ESMfine/`: locally downloaded v4 model directory, not tracked
  in Git.
- `PhageRBPDetect_predictions.csv`: generated combined model/Pharokka
  predictions.
- `RBPs.csv`: generated final filtered candidate RBP table.

## 📝 Notes and limitations

- Full dataset generation is long-running and disk-intensive.
- `PhageRBPdetect_model/` is not included in a fresh GitHub clone and is not
  used by the v4 ESM-2 inference script.
- ESM-2 sequences are truncated at the configured maximum length; very long
  proteins may lose sequence content.
- CPU inference is usable but substantially slower than GPU inference.
- The model's label mapping should be verified before scientific use.
- The downstream consensus scheme is a comparison aid, not a replacement for
  biological validation.
