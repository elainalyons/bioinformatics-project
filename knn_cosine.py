#!/usr/bin/env python3
"""Evaluate a binary kNN classifier using cosine similarity of EVO2 embeddings."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


def normalize(matrix: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(matrix, axis=1, keepdims=True)
    if np.any(norms == 0):
        raise ValueError("zero-norm embedding encountered")
    return matrix / norms


def predict(train_x: np.ndarray, train_y: np.ndarray, test_x: np.ndarray, k: int) -> np.ndarray:
    similarities = test_x @ train_x.T
    neighbor_indices = np.argpartition(similarities, -k, axis=1)[:, -k:]
    neighbor_labels = train_y[neighbor_indices]
    # In an even-k tie, prefer the label of the closest neighbor.
    votes = neighbor_labels.mean(axis=1)
    closest = neighbor_indices[np.arange(len(test_x)), np.argmax(np.take_along_axis(similarities, neighbor_indices, axis=1), axis=1)]
    return np.where(votes == 0.5, train_y[closest], votes > 0.5).astype(int)


def metrics(y: np.ndarray, predicted: np.ndarray) -> dict[str, float | int]:
    tp = int(np.sum((y == 1) & (predicted == 1))); tn = int(np.sum((y == 0) & (predicted == 0)))
    fp = int(np.sum((y == 0) & (predicted == 1))); fn = int(np.sum((y == 1) & (predicted == 0)))
    sensitivity = tp / (tp + fn) if tp + fn else float("nan")
    specificity = tn / (tn + fp) if tn + fp else float("nan")
    precision = tp / (tp + fp) if tp + fp else float("nan")
    denominator = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {"n": len(y), "tp": tp, "tn": tn, "fp": fp, "fn": fn,
            "accuracy": (tp + tn) / len(y), "balanced_accuracy": (sensitivity + specificity) / 2,
            "sensitivity": sensitivity, "specificity": specificity, "precision": precision,
            "mcc": ((tp * tn - fp * fn) / denominator) if denominator else float("nan")}


def stratified_folds(y: np.ndarray, folds: int, seed: int) -> list[np.ndarray]:
    rng = np.random.default_rng(seed)
    result = [[] for _ in range(folds)]
    for label in (0, 1):
        indices = np.flatnonzero(y == label); rng.shuffle(indices)
        for number, index in enumerate(indices): result[number % folds].append(index)
    return [np.asarray(indices, dtype=int) for indices in result]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--embeddings", default="data/hnf1a_evo2_embeddings.npz")
    parser.add_argument("--metadata", default="data/hnf1a_embedding_metadata.csv")
    parser.add_argument("--k", type=int, nargs="+", default=[1, 3, 5, 7, 11])
    parser.add_argument("--folds", type=int, default=5)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--leave-one-gene-out", action="store_true")
    parser.add_argument("--output", default="data/hnf1a_knn_cosine_results.json")
    parser.add_argument("--predictions-output", default="data/hnf1a_knn_oof_predictions.csv", help="per-variant held-out predictions for model comparison")
    args = parser.parse_args()
    x = normalize(np.load(args.embeddings)["embeddings"].astype(np.float32))
    with Path(args.metadata).open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(x) != len(rows): raise ValueError("embedding and metadata row counts differ")
    y = np.asarray([int(row["Target"]) for row in rows])
    if set(y) != {0, 1}: raise ValueError("Target must contain both 0 and 1")
    if args.leave_one_gene_out:
        groups = sorted({row["Gene"] for row in rows})
        test_sets = [np.asarray([i for i, row in enumerate(rows) if row["Gene"] == group]) for group in groups]
        split_names = groups
    else:
        test_sets = stratified_folds(y, args.folds, args.seed); split_names = [f"fold_{i + 1}" for i in range(len(test_sets))]
    report: dict[str, object] = {"n_samples": len(rows), "embedding_dimension": int(x.shape[1]), "splits": split_names, "results": {}}
    prediction_rows: list[dict[str, str | int]] = []
    all_indices = np.arange(len(y))
    for k in args.k:
        predictions = np.empty(len(y), dtype=int)
        for test_indices in test_sets:
            train_indices = np.setdiff1d(all_indices, test_indices, assume_unique=True)
            if k > len(train_indices): raise ValueError(f"k={k} exceeds smallest training split ({len(train_indices)})")
            predictions[test_indices] = predict(x[train_indices], y[train_indices], x[test_indices], k)
        result = metrics(y, predictions)
        report["results"][str(k)] = result
        for row, target, predicted in zip(rows, y, predictions):
            prediction_rows.append({
                "VariationID": row.get("VariationID", ""),
                "Gene": row.get("Gene", ""),
                "SNP": row.get("SNP", ""),
                "Canonical SPDI": row.get("Canonical SPDI", ""),
                "Target": int(target),
                "k": k,
                "KNN_Prediction": int(predicted),
            })
        print(f"k={k}: balanced accuracy={result['balanced_accuracy']:.3f}, MCC={result['mcc']:.3f}, accuracy={result['accuracy']:.3f}")
    Path(args.output).write_text(json.dumps(report, indent=2, allow_nan=True) + "\n", encoding="utf-8")
    with Path(args.predictions_output).open("w", newline="", encoding="utf-8") as handle:
        fields = ["VariationID", "Gene", "SNP", "Canonical SPDI", "Target", "k", "KNN_Prediction"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(prediction_rows)
    print(f"Wrote {args.output}")
    print(f"Wrote held-out predictions to {args.predictions_output}")


if __name__ == "__main__":
    main()
