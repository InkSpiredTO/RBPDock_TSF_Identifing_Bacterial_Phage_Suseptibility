#!/usr/bin/env python3

import argparse
import csv
from pathlib import Path


REPOSITORY_DIR = Path(__file__).resolve().parent
DEFAULT_PREDICTIONS_CSV = REPOSITORY_DIR / "PhageRBPDetect_predictions.csv"
DEFAULT_PHAGES_CSV = REPOSITORY_DIR / "phagedive_ecoli_phages.csv"
DEFAULT_OUTPUT_CSV = REPOSITORY_DIR / "RBPs.csv"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Remove consensus-4 predictions and order the rest by phage metadata."
    )
    parser.add_argument(
        "--predictions",
        type=Path,
        default=DEFAULT_PREDICTIONS_CSV,
        help="Source PhageRBPDetect_predictions.csv",
    )
    parser.add_argument(
        "--phages",
        type=Path,
        default=DEFAULT_PHAGES_CSV,
        help="PhageDive metadata CSV used for phage ordering",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=DEFAULT_OUTPUT_CSV,
        help="Output RBPs.csv",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    predictions_path = args.predictions.resolve()
    phages_path = args.phages.resolve()
    output_path = args.output.resolve()

    if not predictions_path.is_file():
        raise SystemExit(f"Predictions CSV not found: {predictions_path}")
    if not phages_path.is_file():
        raise SystemExit(f"Phage metadata CSV not found: {phages_path}")

    csv.field_size_limit(100_000_000)

    with phages_path.open("r", encoding="utf-8-sig", newline="") as handle:
        phage_rows = list(csv.DictReader(handle))
    if not phage_rows:
        raise SystemExit(f"No phage metadata rows found in {phages_path}")

    phage_order = {}
    for index, row in enumerate(phage_rows):
        phage_id = (row.get("ID") or "").strip()
        if phage_id:
            phage_order.setdefault(phage_id, index)

    with predictions_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"phage id", "protein_consensus"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise SystemExit(
                f"{predictions_path} must contain columns: "
                f"{', '.join(sorted(required))}"
            )
        fieldnames = reader.fieldnames
        filtered_rows = []
        unmapped_ids = set()

        for row in reader:
            if (row.get("protein_consensus") or "").strip() == "4":
                continue
            phage_id = (row.get("phage id") or "").strip()
            if phage_id not in phage_order:
                unmapped_ids.add(phage_id)
                continue
            filtered_rows.append(row)

    if unmapped_ids:
        formatted_ids = ", ".join(sorted(unmapped_ids))
        raise SystemExit(f"Prediction phage IDs not found in metadata: {formatted_ids}")

    filtered_rows.sort(
        key=lambda row: (
            phage_order[(row.get("phage id") or "").strip()],
            (row.get("protein_name") or "").strip(),
        )
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(filtered_rows)

    print(
        f"Wrote {len(filtered_rows)} rows to {output_path}; "
        f"ordered by {phages_path.name}"
    )


if __name__ == "__main__":
    main()
