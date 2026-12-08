#!/usr/bin/env python3
"""Retrieve EVEE pathogenicity scores for model variants.

EVEE is queried through its public, lightweight search endpoint using the
ClinVar VariationID. The output can later be joined to kNN predictions using
VariationID and evaluated against the same ClinVar Target labels.
"""

from __future__ import annotations

import argparse
import csv
import time
from pathlib import Path

import requests


EVEE_SEARCH_URL = "https://xix0d0o8le.execute-api.us-east-1.amazonaws.com/variants/search"
OUTPUT_FIELDS = [
    "VariationID", "Gene", "SNP", "Canonical SPDI", "Target",
    "EVEE_Variant_ID", "EVEE_Pathogenicity", "EVEE_Classification", "EVEE_Status",
]


def classify(score: float | None) -> str:
    """Use the EVEE website's descriptive <20% / >80% score bands."""
    if score is None:
        return ""
    if score >= 0.8:
        return "pathogenic-like"
    if score <= 0.2:
        return "benign-like"
    return "uncertain"


def lookup(session: requests.Session, variation_id: str, expected_gene: str, retries: int) -> dict[str, object]:
    """Fetch one exact ClinVar VariationID, retrying only transient failures."""
    for attempt in range(retries):
        try:
            response = session.get(EVEE_SEARCH_URL, params={"q": variation_id}, timeout=30)
            response.raise_for_status()
            matches = response.json()
            exact = next((item for item in matches if str(item.get("v", "")) and str(item.get("g", "")) == expected_gene), None)
            # VariationID lookup normally returns one exact match. Keep the result
            # only if the returned record can be checked against the requested ID.
            if not exact:
                return {"EVEE_Status": "not_found"}
            score = exact.get("s")
            score = float(score) if score is not None else None
            return {
                "EVEE_Variant_ID": exact.get("v", ""),
                "EVEE_Pathogenicity": score if score is not None else "",
                "EVEE_Classification": classify(score),
                "EVEE_Status": "ok",
            }
        except (requests.RequestException, ValueError) as exc:
            if attempt == retries - 1:
                return {"EVEE_Status": f"error: {exc}"}
            time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="data/hnf1a_embedding_metadata.csv")
    parser.add_argument("--output", default="data/hnf1a_evee_scores.csv")
    parser.add_argument("--sleep", type=float, default=0.15, help="seconds between API requests")
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument("--no-resume", action="store_true", help="discard existing output and fetch every row again")
    args = parser.parse_args()
    if args.sleep < 0 or args.retries < 1:
        parser.error("--sleep must be non-negative and --retries must be positive")

    with Path(args.input).open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        parser.error("input has no rows")
    if not all(row.get("VariationID") for row in rows):
        parser.error("input must contain a non-empty VariationID column")

    output = Path(args.output)
    completed: set[str] = set()
    if output.exists() and not args.no_resume:
        with output.open(newline="", encoding="utf-8") as handle:
            # Keep the latest saved result for each ID. This also repairs any
            # duplicate rows created when a previously interrupted process
            # continued while a resume was started.
            saved_by_id = {
                row["VariationID"]: row
                for row in csv.DictReader(handle)
                if row.get("VariationID")
            }
        completed = set(saved_by_id)
        with output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS)
            writer.writeheader()
            for row in saved_by_id.values():
                writer.writerow({key: row.get(key, "") for key in OUTPUT_FIELDS})
    else:
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w", newline="", encoding="utf-8") as handle:
            csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS).writeheader()

    remaining = [row for row in rows if row["VariationID"] not in completed]
    print(f"Fetching EVEE scores for {len(remaining)} of {len(rows)} variants.")
    with output.open("a", newline="", encoding="utf-8") as handle, requests.Session() as session:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS)
        for number, row in enumerate(remaining, start=1):
            result = lookup(session, row["VariationID"], row.get("Gene", ""), args.retries)
            writer.writerow({key: row.get(key, "") for key in OUTPUT_FIELDS} | result)
            handle.flush()
            print(f"[{number}/{len(remaining)}] {row['VariationID']}: {result['EVEE_Status']}")
            if number < len(remaining):
                time.sleep(args.sleep)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
