#!/usr/bin/env python3
"""Create the HNF1A-only labeled benchmark used by the first model."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="data/evee_dataset.csv")
    parser.add_argument("--output", default="data/hnf1a_dataset.csv")
    args = parser.parse_args()

    with Path(args.input).open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source)
        if not reader.fieldnames:
            parser.error("input CSV has no header")
        rows = [row for row in reader if row.get("Gene") == "HNF1A"]
        fieldnames = reader.fieldnames
    if not rows:
        parser.error("no HNF1A rows found")
    if {row.get("Target") for row in rows} != {"0", "1"}:
        parser.error("HNF1A subset must contain both Target=0 and Target=1")

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as destination:
        writer = csv.DictWriter(destination, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    pathogenic = sum(row["Target"] == "1" for row in rows)
    benign = len(rows) - pathogenic
    print(f"Wrote {output}: {len(rows)} HNF1A variants ({pathogenic} pathogenic, {benign} benign).")


if __name__ == "__main__":
    main()
