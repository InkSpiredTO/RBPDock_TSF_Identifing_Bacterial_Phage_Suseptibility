import argparse
import csv
import os
from pathlib import Path


TARGET_CATEGORIES = {"tail", "unknown function"}
FILENAME = "pharokka_cds_final_merged_output.tsv"
UNFILTERED_FILENAME = "unfiltered_pharokka_cds_final_merged_output.tsv"
PROTEIN_FILENAME = "phanotate.faa"
UNFILTERED_PROTEIN_FILENAME = "unfiltered_phanotate.faa"
MIN_AMINO_ACIDS = 100


def read_fasta(path):
    records = []
    header = None
    sequence_lines = []

    def save_record():
        if header is not None:
            records.append((header[1:].split()[0], header, sequence_lines[:]))

    with path.open("r", encoding="utf-8") as fasta_file:
        for raw_line in fasta_file:
            line = raw_line.strip()
            if line.startswith(">"):
                save_record()
                header = line
                sequence_lines = []
            elif line:
                sequence_lines.append(line)
    save_record()
    return records


def protein_lengths(records):
    return {
        gene: len("".join(sequence_lines).replace("*", "").strip())
        for gene, _header, sequence_lines in records
    }


def coordinate_amino_acid_length(row):
    try:
        start = int(row["start"])
        stop = int(row["stop"])
    except (KeyError, TypeError, ValueError):
        return 0
    return (abs(stop - start) + 1) // 3


def filter_tsv(path):
    unfiltered_path = path.with_name(UNFILTERED_FILENAME)
    protein_path = path.with_name(PROTEIN_FILENAME)
    unfiltered_protein_path = path.with_name(UNFILTERED_PROTEIN_FILENAME)
    if unfiltered_path.exists() or unfiltered_protein_path.exists():
        raise FileExistsError(
            f"An unfiltered TSV or protein file already exists; "
            "refusing to overwrite or re-filter"
        )
    if not protein_path.is_file():
        raise FileNotFoundError(f"{protein_path} does not exist")

    protein_records = read_fasta(protein_path)
    lengths = protein_lengths(protein_records)

    with path.open("r", encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"{path}: TSV has no header")
        if "category" not in reader.fieldnames:
            raise ValueError(f"{path}: TSV does not contain a 'category' column")
        if "gene" not in reader.fieldnames:
            raise ValueError(f"{path}: TSV does not contain a 'gene' column")

        fieldnames = reader.fieldnames
        rows = []
        for row in reader:
            category_matches = (
                (row.get("category") or "").strip().lower() in TARGET_CATEGORIES
            )
            amino_acid_length = lengths.get(
                row.get("gene", ""), coordinate_amino_acid_length(row)
            )
            if category_matches and amino_acid_length >= MIN_AMINO_ACIDS:
                rows.append(row)

    kept_genes = {row["gene"] for row in rows}
    tsv_temporary_path = path.with_name(f".{path.name}.tmp")
    protein_temporary_path = protein_path.with_name(f".{protein_path.name}.tmp")
    try:
        with tsv_temporary_path.open("w", encoding="utf-8", newline="") as destination:
            writer = csv.DictWriter(
                destination,
                fieldnames=fieldnames,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)

        with protein_temporary_path.open("w", encoding="utf-8") as destination:
            for gene, header, sequence_lines in protein_records:
                if gene in kept_genes:
                    destination.write(f"{header}\n")
                    destination.write("\n".join(sequence_lines))
                    destination.write("\n")

        path.rename(unfiltered_path)
        protein_path.rename(unfiltered_protein_path)
        os.replace(tsv_temporary_path, path)
        os.replace(protein_temporary_path, protein_path)
    except Exception:
        tsv_temporary_path.unlink(missing_ok=True)
        protein_temporary_path.unlink(missing_ok=True)
        if unfiltered_path.exists() and not path.exists():
            unfiltered_path.rename(path)
        if unfiltered_protein_path.exists() and not protein_path.exists():
            unfiltered_protein_path.rename(protein_path)
        raise

    return len(rows)


def main():
    repository_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description="Keep tail/unknown-function rows with at least 100 amino acids."
    )
    parser.add_argument(
        "output_dir",
        nargs="?",
        type=Path,
        default=repository_dir / "output_pharokka",
        help="Directory containing Pharokka subdirectories (default: output_pharokka)",
    )
    args = parser.parse_args()
    output_dir = args.output_dir
    if not output_dir.is_absolute():
        output_dir = repository_dir / output_dir

    if not output_dir.is_dir():
        raise SystemExit(f"Output directory not found: {output_dir}")

    files = [
        path
        for directory in output_dir.rglob("*")
        if directory.is_dir()
        for path in (directory / FILENAME,)
        if path.is_file()
    ]
    if not files:
        raise SystemExit(f"No {FILENAME} files found under: {output_dir}")

    total_rows = 0
    for path in sorted(files):
        unfiltered_path = path.with_name(UNFILTERED_FILENAME)
        unfiltered_protein_path = path.with_name(UNFILTERED_PROTEIN_FILENAME)
        if unfiltered_path.exists() or unfiltered_protein_path.exists():
            print(
                f"{path.relative_to(output_dir)}: skipped; "
                "an unfiltered TSV or protein file already exists"
            )
            continue
        row_count = filter_tsv(path)
        total_rows += row_count
        print(f"{path.relative_to(output_dir)}: kept {row_count} rows")

    print(f"Processed {len(files)} files; kept {total_rows} rows total.")


if __name__ == "__main__":
    main()
