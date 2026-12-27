#!/usr/bin/env python3

import argparse
import csv
import io
import re
import time
from pathlib import Path

import requests
from bs4 import BeautifulSoup


BASE_URL = "https://phagedive.dsmz.de"
CSV_URL = f"{BASE_URL}/advsearch/csv"
SEARCH_PARAMS = {
    "fg[1][gc]": "OR",
    "fg[1][fl][3][fd]": "Host species",
    "fg[1][fl][3][fo]": "contains",
    "fg[1][fl][3][fv]": "Escherichia",
    "fg[1][fl][3][fvd]": "host-host_species-6",
}
NCBI_EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
USER_AGENT = "RBPDock-PhageDive-downloader/1.0"


def download_csv(session):
    response = session.get(CSV_URL, params=SEARCH_PARAMS, timeout=60)
    response.raise_for_status()
    return response.text


def parse_exported_csv(csv_text):
    lines = csv_text.splitlines()
    header_index = next(
        (i for i, line in enumerate(lines) if line.startswith("ID,")),
        None,
    )
    if header_index is None:
        raise RuntimeError("PhageDive CSV did not contain the expected ID header")
    return list(csv.DictReader(io.StringIO("\n".join(lines[header_index:]))))


def table_values(soup, heading_text):
    heading = next(
        (h for h in soup.find_all(["h3", "h4"]) if heading_text.lower() in h.get_text(" ", strip=True).lower()),
        None,
    )
    if heading is None:
        return []

    table = heading.find_next("table")
    if table is None:
        return []

    headers = [th.get_text(" ", strip=True) for th in table.select("thead th")]
    rows = []
    for tr in table.select("tbody tr"):
        cells = [td.get_text(" ", strip=True) for td in tr.select("td")]
        if headers and len(cells) >= len(headers):
            rows.append(dict(zip(headers, cells)))
    return rows


def first_value(rows, field):
    for row in rows:
        value = row.get(field, "").strip()
        if value:
            return value
    return ""


def extract_accessions(soup):
    rows = table_values(soup, "Sequence genome")
    accessions = []
    for row in rows:
        text = row.get("Accession number", "")
        accessions.extend(re.findall(r"[A-Z]{1,6}[0-9]{4,}(?:\.[0-9]+)?", text))
    if not accessions:
        sequence_heading = soup.find("h5", string=re.compile(r"Sequence genome", re.I))
        if sequence_heading:
            sequence_span = sequence_heading.find_next_sibling("span")
            if sequence_span:
                accessions.extend(
                    re.findall(
                        r"[A-Z]{1,6}[0-9]{4,}(?:\.[0-9]+)?",
                        sequence_span.get_text(" ", strip=True),
                    )
                )
    # Preserve order and remove duplicates.
    return list(dict.fromkeys(accessions))


def download_fasta(session, accession):
    response = session.get(
        NCBI_EFETCH_URL,
        params={"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"},
        timeout=60,
    )
    if response.status_code != 200:
        return ""
    fasta = response.text.strip()
    return fasta if fasta.startswith(">") and "\n" in fasta else ""


def get_strain_data(session, strain_id, delay):
    response = session.get(f"{BASE_URL}/strain/{strain_id}", timeout=60)
    if response.status_code == 404:
        return None
    response.raise_for_status()
    soup = BeautifulSoup(response.text, "html.parser")

    morphology = table_values(soup, "Morphology")
    life_cycle = table_values(soup, "Life cycle")
    morphotype = first_value(morphology, "Morphotype")
    if not morphotype:
        heading = soup.find("h5", string=re.compile(r"Morphotype", re.I))
        if heading:
            morphotype_span = heading.find_next_sibling("span")
            morphotype = morphotype_span.get_text(" ", strip=True) if morphotype_span else ""

    sequence = ""
    for accession in extract_accessions(soup):
        sequence = download_fasta(session, accession)
        if sequence:
            break
        time.sleep(delay)

    return {
        "Morphotype": morphotype,
        "Plaque Description": (
            first_value(morphology, "Plaque description")
            or first_value(morphology, "Plaque Description")
        ),
        "Type phage": first_value(life_cycle, "Type phage"),
        "Type cycle": first_value(life_cycle, "Type cycle"),
        "Phage sequences": sequence,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Download E. coli phage metadata and sequences from PhageDive into separate CSV files."
    )
    parser.add_argument("--output", default="phagedive_ecoli_phages.csv", help="Metadata CSV output")
    parser.add_argument("--sequences-output", default="phagedive_ecoli_phage_sequences.csv", help="Sequence-only CSV output")
    parser.add_argument("--excluded-output", default="excluded_phages.txt")
    parser.add_argument("--limit", type=int, help="Only process this many matching rows (for testing)")
    parser.add_argument("--delay", type=float, default=0.35, help="Delay in seconds between NCBI requests")
    args = parser.parse_args()

    session = requests.Session()
    session.headers["User-Agent"] = USER_AGENT
    rows = parse_exported_csv(download_csv(session))
    ecoli_rows = [
        row for row in rows
        if re.search(r"Escherichia coli", row.get("Host species", ""), re.I)
    ]
    if args.limit is not None:
        ecoli_rows = ecoli_rows[:args.limit]

    output_rows = []
    excluded = []
    for index, row in enumerate(ecoli_rows, start=1):
        strain_id = row.get("ID", "").strip()
        name = row.get("Name", "").strip()
        print(f"[{index}/{len(ecoli_rows)}] {name}", flush=True)
        try:
            details = get_strain_data(session, strain_id, args.delay)
        except requests.RequestException as exc:
            print(f"  request failed: {exc}", flush=True)
            details = None

        if not details or not details["Phage sequences"]:
            excluded.append(name)
            continue

        output_rows.append({
            "ID": strain_id,
            "Name": name,
            "Type cycle": details["Type cycle"],
            "Type phage": details["Type phage"],
            "Morphotype": details["Morphotype"],
            "Plaque Description": details["Plaque Description"],
            "Phage sequences": details["Phage sequences"],
        })
        time.sleep(args.delay)

    metadata_fieldnames = [
        "ID",
        "Name",
        "Type cycle",
        "Type phage",
        "Morphotype",
        "Plaque Description",
    ]
    with open(args.output, "w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=metadata_fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(output_rows)

    with open(args.sequences_output, "w", newline="", encoding="utf-8") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=["Phage sequences"])
        writer.writeheader()
        writer.writerows({"Phage sequences": row["Phage sequences"]} for row in output_rows)

    excluded_path = Path(args.excluded_output)
    with excluded_path.open("w", encoding="utf-8") as excluded_file:
        excluded_file.write(f"This .txt file documents the e.coli phages on Phage Dive that have \nbeen excluded from the csv created by the download_phage_csv.py file.\n The excluded phages have been documented here for your reference.\n\nExcluded phage count: {len(excluded)}\n")
        for name in excluded:
            excluded_file.write(f"{name}\n")

    print(f"Wrote {len(output_rows)} metadata records to {args.output}")
    print(f"Wrote {len(output_rows)} sequences to {args.sequences_output}")
    print(f"Excluded {len(excluded)} phages; names written to {excluded_path}")


if __name__ == "__main__":
    main()
