#!/usr/bin/env python3
"""Run the fine-tuned PhageRBPdetect ESM model on protein FASTA or phage genomes."""

import argparse
import csv
from io import StringIO
from pathlib import Path

import pandas as pd
import torch
from Bio import SeqIO
from Bio.Seq import Seq
from tqdm import tqdm
from transformers import AutoModelForSequenceClassification, AutoTokenizer


STOP_CODONS = {"TAA", "TAG", "TGA"}
VALID_PROTEIN_CHARS = set("ACDEFGHIKLMNPQRSTVWYBXZJUO")


def extract_orfs(genome_fasta, min_amino_acids=30):
    proteins = []
    for record in SeqIO.parse(StringIO(genome_fasta), "fasta"):
        sequence = str(record.seq).upper()
        sequence = "".join(base for base in sequence if base in "ACGTUN")
        if not sequence:
            continue
        for strand, dna in (("+", Seq(sequence)), ("-", Seq(sequence).reverse_complement())):
            for frame in range(3):
                for start in range(frame, len(dna) - 2, 3):
                    if str(dna[start:start + 3]) != "ATG":
                        continue
                    for stop in range(start + 3, len(dna) - 2, 3):
                        if str(dna[stop:stop + 3]) in STOP_CODONS:
                            protein = str(dna[start:stop].translate(to_stop=True)).upper()
                            if len(protein) >= min_amino_acids:
                                proteins.append((strand, frame + 1, start + 1, protein))
                            break
    return proteins


def read_fasta_proteins(path):
    records = []
    for record in SeqIO.parse(path, "fasta"):
        protein = str(record.seq).upper()
        if protein and set(protein) <= VALID_PROTEIN_CHARS:
            records.append((record.id, protein))
    return records


def read_csv_genomes(path, sequence_column):
    csv.field_size_limit(100_000_000)
    records = []
    with open(path, newline="", encoding="utf-8") as csv_file:
        reader = csv.DictReader(csv_file)
        if sequence_column not in (reader.fieldnames or []):
            raise ValueError(f"CSV column '{sequence_column}' not found; columns: {reader.fieldnames}")
        for row in reader:
            records.append((row.get("Name") or row.get("ID") or f"row-{len(records) + 1}", row.get(sequence_column, "")))
    return records


def predict(records, model_dir, output_path, batch_size):
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    tokenizer = AutoTokenizer.from_pretrained(model_dir, local_files_only=True)
    model = AutoModelForSequenceClassification.from_pretrained(model_dir, local_files_only=True)
    model.to(device).eval()

    output_rows = []
    for start in tqdm(range(0, len(records), batch_size), desc="Predicting"):
        batch = records[start:start + batch_size]
        names = [row[0] for row in batch]
        sequences = [row[1] for row in batch]
        encoded = tokenizer(sequences, return_tensors="pt", padding=True, truncation=True).to(device)
        with torch.no_grad():
            logits = model(**encoded).logits
            probabilities = torch.softmax(logits, dim=-1)[:, 1].cpu().tolist()
            labels = logits.argmax(dim=-1).cpu().tolist()
        for name, sequence, label, score in zip(names, sequences, labels, probabilities):
            output_rows.append({"protein_name": name, "protein_sequence": sequence, "preds": label, "score": score})

    pd.DataFrame(output_rows).to_csv(output_path, index=False)
    print(f"Wrote {len(output_rows)} predictions to {output_path}")


def parse_args():
    parser = argparse.ArgumentParser(description="Predict RBP proteins with the fine-tuned PhageRBPdetect ESM model.")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--input-csv", help="CSV containing genome FASTA data")
    source.add_argument("--input-fasta", help="Protein or genome FASTA")
    parser.add_argument("--csv-column", default="Phage sequences", help="CSV column containing genome FASTA")
    parser.add_argument("--model-dir", default="../data/RBPdetect_v4_ESMfine", help="Local fine-tuned model directory")
    parser.add_argument("--output", default="predictions.csv")
    parser.add_argument("--batch-size", type=int, default=16)
    parser.add_argument("--min-amino-acids", type=int, default=30)
    parser.add_argument("--protein-fasta", action="store_true", help="Treat --input-fasta as protein FASTA instead of genome FASTA")
    parser.add_argument("--limit", type=int, help="Only process this many source records")
    return parser.parse_args()

def main():
    args = parse_args()
    if args.input_csv:
        genomes = read_csv_genomes(args.input_csv, args.csv_column)
        records = []
        for genome_name, genome_fasta in (genomes[:args.limit] if args.limit else genomes):
            for strand, frame, position, protein in extract_orfs(genome_fasta, args.min_amino_acids):
                records.append((f"{genome_name}|{strand}{frame}:{position}", protein))
    elif args.input_fasta:
        if args.protein_fasta:
            records = read_fasta_proteins(args.input_fasta)
        else:
            records = []
            genome_text = Path(args.input_fasta).read_text(encoding="utf-8")
            for record in SeqIO.parse(StringIO(genome_text), "fasta"):
                for strand, frame, position, protein in extract_orfs(record.format("fasta"), args.min_amino_acids):
                    records.append((f"{record.id}|{strand}{frame}:{position}", protein))
    else:
        default_csv = Path(__file__).with_name("phagedive_ecoli_phage_sequences.csv")
        if not default_csv.exists():
            raise SystemExit("No input supplied and default phagedive_ecoli_phage_sequences.csv was not found")
        genomes = read_csv_genomes(default_csv, args.csv_column)
        records = []
        for genome_name, genome_fasta in (genomes[:args.limit] if args.limit else genomes):
            for strand, frame, position, protein in extract_orfs(genome_fasta, args.min_amino_acids):
                records.append((f"{genome_name}|{strand}{frame}:{position}", protein))

    if args.limit is not None and args.input_fasta:
        records = records[:args.limit]
    if not records:
        raise SystemExit("No protein sequences found")
    predict(records, args.model_dir, args.output, args.batch_size)


if __name__ == "__main__":
    main()
