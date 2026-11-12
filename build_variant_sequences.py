#!/usr/bin/env python3
"""Create alternate-allele genomic windows from ClinVar SPDI records.

The EVO2 embedding endpoint accepts DNA strings, not rsIDs.  This script uses
the reference accession and allele from the ``Canonical SPDI`` column to make
one sequence per variant, with the alternate allele placed at the centre.
"""

from __future__ import annotations

import argparse
import csv
import ssl
import time
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def parse_spdi(value: str) -> tuple[str, int, str, str]:
    """Return accession, zero-based position, deleted allele, inserted allele."""
    accession, position, deleted, inserted = value.split(":", 3)
    if not accession or not deleted or not inserted or deleted == "-" or inserted == "-":
        raise ValueError("only non-empty substitution alleles are supported")
    return accession, int(position), deleted.upper(), inserted.upper()


def fetch_fasta(accession: str, start_1based: int, end_1based: int, timeout: int, retries: int, insecure: bool) -> str:
    params = urlencode({
        "db": "nuccore", "id": accession, "seq_start": start_1based,
        "seq_stop": end_1based, "rettype": "fasta", "retmode": "text",
    })
    url = f"{EUTILS}?{params}"
    for attempt in range(retries):
        try:
            context = ssl._create_unverified_context() if insecure else None
            with urlopen(url, timeout=timeout, context=context) as response:
                fasta = response.read().decode("utf-8")
            sequence = "".join(line.strip() for line in fasta.splitlines() if not line.startswith(">"))
            if sequence:
                return sequence.upper()
            raise RuntimeError("NCBI returned an empty FASTA record")
        except (HTTPError, URLError, TimeoutError) as exc:
            if attempt == retries - 1:
                raise RuntimeError(f"could not fetch {accession}:{start_1based}-{end_1based}: {exc}") from exc
            time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def build_sequence(spdi: str, flank: int, timeout: int, retries: int, insecure: bool) -> tuple[str, str]:
    accession, position, reference, alternate = parse_spdi(spdi)
    # SPDI position is zero-based interbase; NCBI EFetch coordinates are one-based inclusive.
    start = position - flank + 1
    end = position + len(reference) + flank
    if start < 1:
        raise ValueError("variant is too close to the start of its reference sequence")
    reference_window = fetch_fasta(accession, start, end, timeout, retries, insecure)
    observed_reference = reference_window[flank:flank + len(reference)]
    if observed_reference != reference:
        raise ValueError(f"reference mismatch (SPDI={reference}, NCBI={observed_reference})")
    alternate_window = reference_window[:flank] + alternate + reference_window[flank + len(reference):]
    return alternate_window, reference_window


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="data/hnf1a_dataset.csv")
    parser.add_argument("--output", default="data/hnf1a_sequences.csv")
    parser.add_argument("--flank", type=int, default=256, help="bases retained on each side of a variant")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--limit", type=int, help="process only the first N rows (useful for a sequence-service smoke test)")
    selection.add_argument("--samples-per-class", type=int, help="select this many pathogenic and benign rows for a balanced classifier smoke test")
    parser.add_argument("--sleep", type=float, default=0.34, help="seconds between NCBI requests")
    parser.add_argument("--timeout", type=int, default=45, help="seconds before an individual NCBI request times out")
    parser.add_argument("--retries", type=int, default=4, help="number of attempts for each NCBI request")
    parser.add_argument("--insecure", action="store_true", help="allow NCBI download despite a local TLS certificate error")
    args = parser.parse_args()
    if args.flank < 1:
        parser.error("--flank must be positive")

    with Path(args.input).open(newline="", encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    if args.limit is not None:
        rows = rows[:args.limit]
    elif args.samples_per_class is not None:
        if args.samples_per_class < 1:
            parser.error("--samples-per-class must be positive")
        pathogenic = [row for row in rows if row.get("Target") == "1"][:args.samples_per_class]
        benign = [row for row in rows if row.get("Target") == "0"][:args.samples_per_class]
        if len(pathogenic) != args.samples_per_class or len(benign) != args.samples_per_class:
            parser.error("input does not contain enough labeled rows for the requested balanced sample")
        rows = pathogenic + benign
    if not rows:
        raise SystemExit("no input rows found")

    if args.timeout < 1 or args.retries < 1:
        parser.error("--timeout and --retries must be positive")
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary_output = output.with_suffix(output.suffix + ".tmp")
    fields = list(rows[0]) + ["EVO2_Sequence", "EVO2_Reference_Sequence", "Sequence_Status"]
    failures = 0
    with temporary_output.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=fields)
        writer.writeheader()
        for number, row in enumerate(rows, start=1):
            row = dict(row)
            try:
                alternate, reference = build_sequence(row["Canonical SPDI"], args.flank, args.timeout, args.retries, args.insecure)
                row.update(EVO2_Sequence=alternate, EVO2_Reference_Sequence=reference, Sequence_Status="ok")
            except (KeyError, ValueError, RuntimeError) as exc:
                failures += 1
                row.update(EVO2_Sequence="", EVO2_Reference_Sequence="", Sequence_Status=f"error: {exc}")
            writer.writerow(row)
            print(f"[{number}/{len(rows)}] {row.get('VariationID', 'unknown')}: {row['Sequence_Status']}")
            if number < len(rows):
                time.sleep(args.sleep)
    temporary_output.replace(output)
    print(f"Wrote {output}; {len(rows) - failures} sequence(s) ready, {failures} failed.")


if __name__ == "__main__":
    main()
