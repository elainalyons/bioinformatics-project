#!/usr/bin/env python3
"""Compare held-out EVO2-kNN predictions with EVEE scores on shared variants."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


def metrics(y: np.ndarray, predicted: np.ndarray) -> dict[str, float | int]:
    tp = int(np.sum((y == 1) & (predicted == 1))); tn = int(np.sum((y == 0) & (predicted == 0)))
    fp = int(np.sum((y == 0) & (predicted == 1))); fn = int(np.sum((y == 1) & (predicted == 0)))
    sensitivity = tp / (tp + fn) if tp + fn else None
    specificity = tn / (tn + fp) if tn + fp else None
    denominator = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {
        "n": int(len(y)), "tp": tp, "tn": tn, "fp": fp, "fn": fn,
        "accuracy": (tp + tn) / len(y),
        "balanced_accuracy": ((sensitivity + specificity) / 2) if sensitivity is not None and specificity is not None else None,
        "sensitivity": sensitivity, "specificity": specificity,
        "mcc": ((tp * tn - fp * fn) / denominator) if denominator else None,
    }


def auroc(y: np.ndarray, scores: np.ndarray) -> float:
    """AUROC from average ranks, including tied scores."""
    positive = int(np.sum(y == 1)); negative = int(np.sum(y == 0))
    if not positive or not negative:
        raise ValueError("AUROC requires both classes")
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty(len(scores), dtype=float)
    cursor = 0
    while cursor < len(order):
        end = cursor + 1
        while end < len(order) and scores[order[end]] == scores[order[cursor]]:
            end += 1
        ranks[order[cursor:end]] = (cursor + 1 + end) / 2
        cursor = end
    return float((ranks[y == 1].sum() - positive * (positive + 1) / 2) / (positive * negative))


def average_precision(y: np.ndarray, scores: np.ndarray) -> float:
    order = np.argsort(-scores, kind="mergesort")
    sorted_y = y[order]
    positives = int(sorted_y.sum())
    if not positives:
        raise ValueError("AUPRC requires positive examples")
    precision = np.cumsum(sorted_y) / np.arange(1, len(sorted_y) + 1)
    return float(precision[sorted_y == 1].sum() / positives)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evee", default="data/hnf1a_evee_scores.csv")
    parser.add_argument("--knn", default="data/hnf1a_knn_oof_predictions.csv")
    parser.add_argument("--k", type=int, default=1)
    parser.add_argument("--output", default="data/hnf1a_evee_vs_knn_comparison.json")
    parser.add_argument("--rows-output", default="data/hnf1a_evee_vs_knn_rows.csv")
    args = parser.parse_args()

    with Path(args.evee).open(newline="", encoding="utf-8") as handle:
        evee = {row["VariationID"]: row for row in csv.DictReader(handle) if row.get("EVEE_Status") == "ok" and row.get("EVEE_Pathogenicity")}
    with Path(args.knn).open(newline="", encoding="utf-8") as handle:
        knn_rows = [row for row in csv.DictReader(handle) if int(row["k"]) == args.k]
    if len({row["VariationID"] for row in knn_rows}) != len(knn_rows):
        raise ValueError("kNN predictions contain duplicate VariationID values")

    joined = []
    for row in knn_rows:
        score_row = evee.get(row["VariationID"])
        if score_row is None:
            continue
        if row["Target"] != score_row["Target"]:
            raise ValueError(f"Target mismatch for VariationID {row['VariationID']}")
        score = float(score_row["EVEE_Pathogenicity"])
        joined.append({
            "VariationID": row["VariationID"], "Gene": row["Gene"], "SNP": row["SNP"],
            "Target": int(row["Target"]), "KNN_Prediction": int(row["KNN_Prediction"]),
            "EVEE_Pathogenicity": score,
            "EVEE_Prediction_0_5": int(score >= 0.5),
            "EVEE_High_Confidence_Prediction": "1" if score >= 0.8 else ("0" if score <= 0.2 else ""),
        })
    if not joined:
        raise ValueError("no variants were scored by both models")

    y = np.asarray([row["Target"] for row in joined])
    knn = np.asarray([row["KNN_Prediction"] for row in joined])
    scores = np.asarray([row["EVEE_Pathogenicity"] for row in joined])
    evee_binary = np.asarray([row["EVEE_Prediction_0_5"] for row in joined])
    high = np.asarray([row["EVEE_High_Confidence_Prediction"] != "" for row in joined])
    evee_high = np.asarray([int(row["EVEE_High_Confidence_Prediction"]) for row in joined if row["EVEE_High_Confidence_Prediction"] != ""])

    report = {
        "k": args.k,
        "n_knn_variants": len(knn_rows),
        "n_evee_scored": len(evee),
        "n_shared_variants": len(joined),
        "knn_on_shared_variants": metrics(y, knn),
        "evee_score_discrimination": {"auroc": auroc(y, scores), "average_precision": average_precision(y, scores)},
        "evee_binary_at_0_5": metrics(y, evee_binary),
        "agreement_at_0_5": {"n": len(y), "fraction": float(np.mean(knn == evee_binary)), "count": int(np.sum(knn == evee_binary))},
        "evee_high_confidence_0_2_0_8": {
            "n": int(np.sum(high)), "coverage": float(np.mean(high)),
            "evee_metrics": metrics(y[high], evee_high), "knn_metrics_on_same_subset": metrics(y[high], knn[high]),
        },
    }
    Path(args.output).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    with Path(args.rows_output).open("w", newline="", encoding="utf-8") as handle:
        fields = list(joined[0])
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(joined)
    print(f"Compared {len(joined)} shared variants; wrote {args.output}")


if __name__ == "__main__":
    main()
