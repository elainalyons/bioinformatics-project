#!/usr/bin/env python3
"""Batch EVO2 sequence embedding with resumable, local output.

Set EVO2_API_TOKEN in the environment.  Tokens are deliberately never accepted
as command-line arguments or written to output files.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import time
from pathlib import Path

import numpy as np
import requests


DEFAULT_URL = "http://dgx03.ai.calpoly.edu:8002/v1/embeddings"


def extract_embeddings(payload: object) -> list[list[float]]:
    """Handle OpenAI-style and common compact embedding response shapes."""
    if isinstance(payload, dict):
        if isinstance(payload.get("data"), list):
            data = sorted(payload["data"], key=lambda item: item.get("index", 0))
            return [item["embedding"] for item in data]
        if isinstance(payload.get("embeddings"), list):
            return payload["embeddings"]
    if isinstance(payload, list):
        return payload
    raise ValueError(f"unrecognised embedding response: {str(payload)[:300]}")


def request_batch(session: requests.Session, url: str, token: str, sequences: list[str], reverse_complement: bool, timeout: int) -> list[list[float]]:
    body = {"sequences": sequences, "include_reverse_complement": reverse_complement}
    for attempt in range(5):
        try:
            response = session.post(url, headers={"Authorization": f"Bearer {token}"}, json=body, timeout=timeout)
            if 400 <= response.status_code < 500:
                detail = response.text[:500].replace("\n", " ")
                raise ValueError(f"endpoint rejected the request ({response.status_code}): {detail}")
            if response.status_code >= 500:
                detail = response.text[:500].replace("\n", " ")
                raise requests.HTTPError(f"endpoint server error ({response.status_code}): {detail}")
            response.raise_for_status()
            vectors = extract_embeddings(response.json())
            if len(vectors) != len(sequences):
                raise ValueError(f"endpoint returned {len(vectors)} embeddings for {len(sequences)} sequences")
            return vectors
        except ValueError:
            raise
        except (requests.RequestException, json.JSONDecodeError) as exc:
            if attempt == 4:
                raise RuntimeError(f"embedding request failed after 5 attempts: {exc}") from exc
            time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def request_with_fallback(session: requests.Session, url: str, token: str, sequences: list[str], reverse_complement: bool, start_index: int, timeout: int) -> list[list[float]]:
    """Retry a failed batch as smaller batches to identify a server-sensitive input."""
    try:
        return request_batch(session, url, token, sequences, reverse_complement, timeout)
    except RuntimeError as exc:
        if len(sequences) == 1:
            raise RuntimeError(f"EVO2 could not embed input sequence {start_index + 1}: {exc}") from exc
        midpoint = len(sequences) // 2
        print(f"Batch beginning at sequence {start_index + 1} failed; retrying smaller batches.")
        return (
            request_with_fallback(session, url, token, sequences[:midpoint], reverse_complement, start_index, timeout)
            + request_with_fallback(session, url, token, sequences[midpoint:], reverse_complement, start_index + midpoint, timeout)
        )


def save_checkpoint(embeddings: list[list[float]], rows: list[dict[str, str]], embedding_path: Path, metadata_path: Path) -> None:
    """Save completed prefix rows, allowing a later invocation to resume safely."""
    np.savez_compressed(embedding_path, embeddings=np.asarray(embeddings, dtype=np.float32))
    with metadata_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="data/hnf1a_sequences.csv")
    parser.add_argument("--output", default="data/hnf1a_evo2_embeddings.npz")
    parser.add_argument("--metadata-output", default="data/hnf1a_embedding_metadata.csv")
    parser.add_argument("--sequence-column", default="EVO2_Sequence")
    parser.add_argument("--batch-size", type=int, default=4, help="sequences per request (the EVO2 service accepts at most 4)")
    parser.add_argument("--limit", type=int, help="embed only the first N valid sequences")
    parser.add_argument("--url", default=DEFAULT_URL)
    parser.add_argument("--request-timeout", type=int, default=45, help="seconds before one embedding request is retried")
    parser.add_argument("--reverse-complement", action="store_true")
    parser.add_argument("--no-resume", action="store_true", help="discard any saved partial output and start again")
    args = parser.parse_args()
    if args.batch_size < 1 or args.request_timeout < 1:
        parser.error("--batch-size and --request-timeout must be positive")
    token = os.environ.get("EVO2_API_TOKEN")
    if not token:
        parser.error("set EVO2_API_TOKEN before running; do not place the token in a file or command history")

    with Path(args.input).open(newline="", encoding="utf-8") as handle:
        rows = [row for row in csv.DictReader(handle) if row.get(args.sequence_column, "").strip()]
    if args.limit is not None:
        rows = rows[:args.limit]
    if not rows:
        parser.error(f"no non-empty values found in column {args.sequence_column!r}")
    sequences = [row[args.sequence_column].strip().upper() for row in rows]
    invalid = [index + 1 for index, sequence in enumerate(sequences) if set(sequence) - set("ACGTN")]
    if invalid:
        parser.error(f"non-IUPAC DNA characters in input sequence rows: {invalid[:10]}")

    output = Path(args.output)
    metadata_output = Path(args.metadata_output)
    output.parent.mkdir(parents=True, exist_ok=True)
    metadata_output.parent.mkdir(parents=True, exist_ok=True)
    partial_embeddings = output.with_suffix(".partial.npz")
    partial_metadata = metadata_output.with_suffix(".partial.csv")
    vectors: list[list[float]] = []
    completed = 0
    if not args.no_resume and partial_embeddings.exists() and partial_metadata.exists():
        vectors = np.load(partial_embeddings)["embeddings"].tolist()
        with partial_metadata.open(newline="", encoding="utf-8") as handle:
            completed_rows = list(csv.DictReader(handle))
        completed = len(vectors)
        if completed != len(completed_rows) or completed > len(rows):
            raise RuntimeError("partial embedding checkpoint does not match its metadata; rerun with --no-resume")
        for saved, current in zip(completed_rows, rows):
            if saved.get("VariationID") != current.get("VariationID") or saved.get(args.sequence_column) != current.get(args.sequence_column):
                raise RuntimeError("partial checkpoint was made from different input rows; rerun with --no-resume")
        print(f"Resuming from {completed}/{len(rows)} completed sequences.")
    elif args.no_resume:
        partial_embeddings.unlink(missing_ok=True)
        partial_metadata.unlink(missing_ok=True)

    with requests.Session() as session:
        for start in range(completed, len(sequences), args.batch_size):
            batch = sequences[start:start + args.batch_size]
            vectors.extend(request_with_fallback(session, args.url, token, batch, args.reverse_complement, start, args.request_timeout))
            save_checkpoint(vectors, rows[:len(vectors)], partial_embeddings, partial_metadata)
            print(f"Embedded {min(start + len(batch), len(sequences))}/{len(sequences)} sequences")
    embeddings = np.asarray(vectors, dtype=np.float32)
    if embeddings.ndim != 2:
        raise RuntimeError(f"expected a 2-D embedding matrix, got shape {embeddings.shape}")
    save_checkpoint(vectors, rows, output, metadata_output)
    partial_embeddings.unlink(missing_ok=True)
    partial_metadata.unlink(missing_ok=True)
    print(f"Wrote {embeddings.shape[0]} x {embeddings.shape[1]} embeddings to {output}")


if __name__ == "__main__":
    main()
