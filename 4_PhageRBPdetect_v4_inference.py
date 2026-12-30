#!/usr/bin/env python3
"""
Run the PhageRBPdetect 2025 ESM-2 v4 fine-tuned model.

By default, the script searches output_pharokka recursively for phanotate.faa
files and writes predictions.csv beside each one.
"""

import argparse
import csv
import hashlib
import re
import shutil
import zipfile
from io import StringIO
from pathlib import Path

import pandas as pd
import requests
import torch
from Bio import SeqIO
from tqdm import tqdm
from transformers import AutoModelForSequenceClassification, AutoTokenizer


REPOSITORY_DIR = Path(__file__).resolve().parent
DEFAULT_OUTPUT_DIR = REPOSITORY_DIR / "output_pharokka"
DEFAULT_MODEL_DIR = REPOSITORY_DIR / "RBPdetect_v4_ESMfine"
DEFAULT_PREDICTIONS_CSV = REPOSITORY_DIR / "PhageRBPDetect_predictions.csv"
DEFAULT_PHAGES_CSV = REPOSITORY_DIR / "phagedive_ecoli_phages.csv"
DEFAULT_SEQUENCES_CSV = REPOSITORY_DIR / "phagedive_ecoli_phage_sequences.csv"
MODEL_URL = (
    "https://zenodo.org/records/14810759/files/"
    "RBPdetect_v4_ESMfine.zip?download=1"
)
MODEL_MD5 = "28359292e054123dab7785ccf318d880"
REQUIRED_MODEL_FILES = (
    "config.json",
    "model.safetensors",
    "special_tokens_map.json",
    "tokenizer_config.json",
    "vocab.txt",
)


def model_is_complete(model_dir):
    model_dir = model_dir.resolve()
    return model_dir.is_dir() and all(
        (model_dir / filename).is_file() for filename in REQUIRED_MODEL_FILES
    )


def md5_file(path):
    digest = hashlib.md5()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def safe_extract(zip_path, destination):
    destination = destination.resolve()
    with zipfile.ZipFile(zip_path) as archive:
        for member in archive.infolist():
            member_path = (destination / member.filename).resolve()
            if destination not in member_path.parents and member_path != destination:
                raise RuntimeError(f"Unsafe path in model archive: {member.filename}")
        archive.extractall(destination)


def download_model(model_dir):
    model_dir = model_dir.resolve()
    model_dir.parent.mkdir(parents=True, exist_ok=True)
    archive_path = model_dir.parent / "RBPdetect_v4_ESMfine.zip"

    if model_is_complete(model_dir):
        print(f"Model already downloaded and complete at {model_dir}; skipping download")
        return

    if model_dir.is_dir():
        missing = [
            filename
            for filename in REQUIRED_MODEL_FILES
            if not (model_dir / filename).is_file()
        ]
        print(
            f"Model directory exists but is incomplete; missing: "
            f"{', '.join(missing)}"
        )

    print(f"Downloading v4 model archive to {archive_path}...")
    with requests.get(MODEL_URL, stream=True, timeout=60) as response:
        response.raise_for_status()
        total = int(response.headers.get("content-length", 0))
        with archive_path.open("wb") as destination:
            with tqdm(total=total, unit="B", unit_scale=True, desc="Downloading") as progress:
                for chunk in response.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        destination.write(chunk)
                        progress.update(len(chunk))

    actual_md5 = md5_file(archive_path)
    if actual_md5.lower() != MODEL_MD5.lower():
        archive_path.unlink(missing_ok=True)
        raise RuntimeError(
            f"Model archive MD5 mismatch: expected {MODEL_MD5}, got {actual_md5}"
        )

    print(f"Extracting model archive to {model_dir.parent}...")
    safe_extract(archive_path, model_dir.parent)

    extracted_dir = model_dir.parent / "RBPdetect_v4_ESMfine"
    if extracted_dir != model_dir:
        if model_dir.exists():
            shutil.rmtree(model_dir)
        extracted_dir.rename(model_dir)

    if not model_is_complete(model_dir):
        raise RuntimeError(f"Model extraction failed: {model_dir} is incomplete")
    print(f"Model ready at {model_dir}")


def read_fasta(path):
    records = []
    with path.open("r", encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            sequence = str(record.seq).strip().upper()
            if sequence:
                records.append((record.id, sequence))
    return records


def output_accession(directory_name):
    return re.sub(r"_\d+$", "", directory_name)


def accession_to_phage_id(metadata_path, sequences_path):
    csv.field_size_limit(100_000_000)
    with metadata_path.open("r", encoding="utf-8-sig", newline="") as handle:
        metadata_rows = list(csv.DictReader(handle))
    with sequences_path.open("r", encoding="utf-8-sig", newline="") as handle:
        sequence_rows = list(csv.DictReader(handle))

    if len(metadata_rows) != len(sequence_rows):
        raise ValueError(
            f"Phage metadata/sequences row counts differ: "
            f"{len(metadata_rows)} metadata rows, {len(sequence_rows)} sequence rows"
        )

    mapping = {}
    for metadata_row, sequence_row in zip(metadata_rows, sequence_rows):
        sequence_text = sequence_row.get("Phage sequences", "")
        for record in SeqIO.parse(StringIO(sequence_text), "fasta"):
            accession = record.id
            phage_id = (metadata_row.get("ID") or "").strip()
            if accession and phage_id:
                mapping[accession] = phage_id
            break

    return mapping


def predict_fasta(
    fasta_path,
    tokenizer,
    model,
    device,
    batch_size,
    max_length,
    phage_id,
    completed_keys,
):
    records = [
        (name, sequence)
        for name, sequence in read_fasta(fasta_path)
        if (str(phage_id), name) not in completed_keys
    ]
    if not records:
        print(f"Skipping {fasta_path}: no new FASTA sequences")
        return []

    output_rows = []
    for start in tqdm(
        range(0, len(records), batch_size),
        desc=fasta_path.parent.name,
        leave=False,
    ):
        batch = records[start:start + batch_size]
        names = [name for name, _sequence in batch]
        sequences = [sequence for _name, sequence in batch]
        encoded = tokenizer(
            sequences,
            return_tensors="pt",
            padding=True,
            truncation=True,
            max_length=max_length,
        )
        encoded = {key: value.to(device) for key, value in encoded.items()}

        with torch.inference_mode():
            logits = model(**encoded).logits
            probabilities = torch.softmax(logits, dim=-1)[:, 1].detach().cpu().tolist()
            labels = logits.argmax(dim=-1).detach().cpu().tolist()

        for name, sequence, label, score in zip(
            names, sequences, labels, probabilities
        ):
            output_rows.append(
                {
                    "phage id": phage_id,
                    "protein_name": name,
                    "protein_sequence": sequence,
                    "preds": int(label),
                    "score": float(score),
                }
            )

    print(f"Processed {len(output_rows)} new predictions from {fasta_path}")
    return output_rows


def load_existing_predictions(output_csv):
    if not output_csv.is_file():
        return [], set()

    csv.field_size_limit(100_000_000)
    with output_csv.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"phage id", "protein_name", "protein_sequence", "preds", "score"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"{output_csv} does not contain the required prediction columns"
            )
        rows = list(reader)

    completed_keys = {
        (str(row.get("phage id", "")).strip(), str(row.get("protein_name", "")).strip())
        for row in rows
    }
    return rows, completed_keys


def read_pharokka_annotations(output_dir, fasta_files, phage_ids):
    annotations = {}
    for fasta_path in fasta_files:
        accession = output_accession(fasta_path.parent.name)
        phage_id = phage_ids.get(accession)
        tsv_path = fasta_path.with_name(
            "pharokka_cds_final_merged_output.tsv"
        )
        if phage_id is None or not tsv_path.is_file():
            continue

        with tsv_path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames is None or "gene" not in reader.fieldnames:
                continue
            for row in reader:
                gene = (row.get("gene") or "").strip()
                if gene:
                    annotations[(str(phage_id), gene)] = row.get("annot", "") or ""
    return annotations


def pharokka_prediction(annotation):
    annot = annotation.lower()
    positive_terms = (
        "tail fiber",
        "tail spike",
        "receptor-binding",
        "receptor binding",
        "adhesin",
    )
    return 1 if any(term in annot for term in positive_terms) else 0


def add_consensus_columns(rows, annotations):
    for row in rows:
        key = (str(row.get("phage id", "")).strip(),
               str(row.get("protein_name", "")).strip())
        annotation = annotations.get(key, "")
        preds_pharokka = pharokka_prediction(annotation)
        preds = int(row.get("preds", 0) or 0)

        row["preds_pharokka"] = preds_pharokka
        row["protein_consensus"] = {
            (1, 1): 1,
            (0, 1): 2,
            (1, 0): 3,
            (0, 0): 4,
        }[(preds, preds_pharokka)]
    return rows


def parse_args():
    parser = argparse.ArgumentParser(
        description="Run the 2025 PhageRBPdetect v4 ESM-2 fine-tuned model."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Root directory to search recursively for phanotate.faa",
    )
    parser.add_argument(
        "--model-dir",
        type=Path,
        default=DEFAULT_MODEL_DIR,
        help="Extracted RBPdetect_v4_ESMfine model directory",
    )
    parser.add_argument(
        "--phages-csv",
        type=Path,
        default=DEFAULT_PHAGES_CSV,
        help="PhageDive phage metadata CSV",
    )
    parser.add_argument(
        "--sequences-csv",
        type=Path,
        default=DEFAULT_SEQUENCES_CSV,
        help="PhageDive sequence CSV retained in the same row order as --phages-csv",
    )
    parser.add_argument("--batch-size", type=int, default=8)
    parser.add_argument("--max-length", type=int, default=1024)
    parser.add_argument(
        "--output-csv",
        type=Path,
        default=DEFAULT_PREDICTIONS_CSV,
        help="Combined prediction CSV outside output_pharokka",
    )
    parser.add_argument(
        "--download-model",
        action="store_true",
        help="Only download/extract RBPdetect_v4_ESMfine if needed, then exit",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    output_dir = args.output_dir.resolve()
    model_dir = args.model_dir.resolve()
    output_csv = args.output_csv.resolve()
    phages_csv = args.phages_csv.resolve()
    sequences_csv = args.sequences_csv.resolve()

    if args.batch_size < 1:
        raise SystemExit("--batch-size must be at least 1")
    if args.max_length < 2:
        raise SystemExit("--max-length must be at least 2")

    if args.download_model:
        download_model(model_dir)
        return

    if not output_dir.is_dir():
        raise SystemExit(f"Output directory not found: {output_dir}")
    if not phages_csv.is_file():
        raise SystemExit(f"Phage metadata CSV not found: {phages_csv}")
    if not sequences_csv.is_file():
        raise SystemExit(f"Phage sequence CSV not found: {sequences_csv}")

    try:
        phage_ids = accession_to_phage_id(phages_csv, sequences_csv)
    except (OSError, csv.Error, ValueError) as exc:
        raise SystemExit(f"Could not map sequence accessions to phage IDs: {exc}") from exc

    if not model_is_complete(model_dir):
        raise SystemExit(
            f"Model directory not found or incomplete: {model_dir}\n"
            "Download/extract RBPdetect_v4_ESMfine.zip, or rerun with "
            "--download-model."
        )

    fasta_files = sorted(output_dir.rglob("phanotate.faa"))
    if not fasta_files:
        raise SystemExit(f"No phanotate.faa files found under {output_dir}")
    pharokka_annotations = read_pharokka_annotations(
        output_dir, fasta_files, phage_ids
    )

    print(f"Found {len(fasta_files)} phanotate.faa files")
    print(f"Using device: {'cuda' if torch.cuda.is_available() else 'cpu'}")

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print("Loading model...")
    tokenizer = AutoTokenizer.from_pretrained(model_dir, local_files_only=True)
    model = AutoModelForSequenceClassification.from_pretrained(
        model_dir, local_files_only=True
    )
    model.to(device)
    model.eval()

    all_output_rows, completed_keys = load_existing_predictions(output_csv)
    newly_predicted = 0
    for fasta_path in fasta_files:
        accession = output_accession(fasta_path.parent.name)
        phage_id = phage_ids.get(accession)
        if phage_id is None:
            raise SystemExit(
                f"No phage ID found for accession '{accession}' "
                f"(directory '{fasta_path.parent.name}')"
            )
        new_rows = predict_fasta(
            fasta_path,
            tokenizer,
            model,
            device,
            args.batch_size,
            args.max_length,
            phage_id,
            completed_keys,
        )
        all_output_rows.extend(new_rows)
        newly_predicted += len(new_rows)
        for row in new_rows:
            completed_keys.add((str(row["phage id"]), row["protein_name"]))

    add_consensus_columns(all_output_rows, pharokka_annotations)
    pd.DataFrame(all_output_rows).to_csv(output_csv, index=False)
    print(
        f"Completed {len(fasta_files)} files with {len(all_output_rows)} "
        f"total predictions ({newly_predicted} new); wrote {output_csv}"
    )


if __name__ == "__main__":
    main()
