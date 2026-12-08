#!/usr/bin/env python3
"""Compare all multi-gene held-out model predictions with EVEE scores."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score, balanced_accuracy_score, matthews_corrcoef, roc_auc_score


def metrics(y: np.ndarray, prediction: np.ndarray) -> dict[str, float | int]:
    tp = int(np.sum((y == 1) & (prediction == 1))); tn = int(np.sum((y == 0) & (prediction == 0)))
    fp = int(np.sum((y == 0) & (prediction == 1))); fn = int(np.sum((y == 1) & (prediction == 0)))
    return {
        "n": int(len(y)), "tp": tp, "tn": tn, "fp": fp, "fn": fn,
        "accuracy": float(np.mean(y == prediction)),
        "balanced_accuracy": float(balanced_accuracy_score(y, prediction)),
        "mcc": float(matthews_corrcoef(y, prediction)),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", default="data/multigene_benchmark/oof_predictions.csv")
    parser.add_argument("--evee", default="data/multigene_evee_scores.csv")
    parser.add_argument("--output", default="data/multigene_benchmark/evee_comparison.json")
    parser.add_argument("--rows-output", default="data/multigene_benchmark/evee_comparison_rows.csv")
    args = parser.parse_args()

    with Path(args.evee).open(newline="", encoding="utf-8") as handle:
        evee = {
            row["VariationID"]: row for row in csv.DictReader(handle)
            if row.get("EVEE_Status") == "ok" and row.get("EVEE_Pathogenicity")
        }
    with Path(args.predictions).open(newline="", encoding="utf-8") as handle:
        predictions = list(csv.DictReader(handle))
    by_model: dict[str, list[dict[str, str]]] = {}
    for row in predictions:
        by_model.setdefault(row["Model"], []).append(row)

    output_rows = []
    model_report = {}
    evee_discrimination = None
    for model, model_rows in sorted(by_model.items()):
        joined = []
        for row in model_rows:
            score_row = evee.get(row["VariationID"])
            if score_row is None:
                continue
            if row["Target"] != score_row["Target"]:
                raise ValueError(f"Target mismatch for VariationID {row['VariationID']}")
            score = float(score_row["EVEE_Pathogenicity"])
            joined.append({
                "VariationID": row["VariationID"], "Gene": row["Gene"], "SNP": row["SNP"], "Target": int(row["Target"]),
                "Model": model, "Model_Prediction": int(row["Prediction"]), "EVEE_Pathogenicity": score,
                "EVEE_Prediction_0_5": int(score >= 0.5),
            })
        if not joined:
            continue
        y = np.asarray([row["Target"] for row in joined])
        model_prediction = np.asarray([row["Model_Prediction"] for row in joined])
        scores = np.asarray([row["EVEE_Pathogenicity"] for row in joined])
        evee_prediction = (scores >= 0.5).astype(int)
        if evee_discrimination is None:
            evee_discrimination = {
                "n": int(len(y)), "auroc": float(roc_auc_score(y, scores)),
                "average_precision": float(average_precision_score(y, scores)),
                "binary_at_0_5": metrics(y, evee_prediction),
            }
        model_report[model] = {
            "n_shared_variants": int(len(y)), "metrics": metrics(y, model_prediction),
            "agreement_with_evee_at_0_5": float(np.mean(model_prediction == evee_prediction)),
        }
        output_rows.extend(joined)
    if not model_report:
        raise ValueError("no shared variants between predictions and EVEE scores")
    report = {
        "n_evee_scored": len(evee), "evee": evee_discrimination,
        "models": model_report,
        "caveat": "This is a ClinVar benchmark comparison, not independent clinical validation; EVEE and the labels may overlap.",
    }
    Path(args.output).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    with Path(args.rows_output).open("w", newline="", encoding="utf-8") as handle:
        fields = ["VariationID", "Gene", "SNP", "Target", "Model", "Model_Prediction", "EVEE_Pathogenicity", "EVEE_Prediction_0_5"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(output_rows)
    print(f"Compared {len(model_report)} models; wrote {args.output}")


if __name__ == "__main__":
    main()
