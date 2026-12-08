#!/usr/bin/env python3
"""Nested leave-one-gene-out benchmark for EVO2 embeddings.

Each outer fold holds out one complete gene. Hyperparameters are selected only
within the other four genes, preventing the held-out gene from influencing
model selection. This compares cosine kNN, regularized logistic regression,
random forest, and a small neural network.
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, balanced_accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.neighbors import KNeighborsClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


RANDOM_SEED = 4448


def l2_normalize(matrix: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(matrix, axis=1, keepdims=True)
    if np.any(norms == 0):
        raise ValueError("zero-norm embedding encountered")
    return matrix / norms


def metric_summary(y: np.ndarray, prediction: np.ndarray) -> dict[str, float | int | None]:
    tp = int(np.sum((y == 1) & (prediction == 1))); tn = int(np.sum((y == 0) & (prediction == 0)))
    fp = int(np.sum((y == 0) & (prediction == 1))); fn = int(np.sum((y == 1) & (prediction == 0)))
    sensitivity = tp / (tp + fn) if tp + fn else None
    specificity = tn / (tn + fp) if tn + fp else None
    return {
        "n": int(len(y)), "tp": tp, "tn": tn, "fp": fp, "fn": fn,
        "accuracy": float(np.mean(y == prediction)),
        "balanced_accuracy": float(balanced_accuracy_score(y, prediction)),
        "mcc": float(matthews_corrcoef(y, prediction)),
        "sensitivity": sensitivity, "specificity": specificity,
    }


def configurations() -> dict[str, list[dict[str, Any]]]:
    return {
        "knn_cosine": [{"k": k} for k in (1, 3, 5, 7, 11)],
        "logistic_regression": [{"C": c} for c in (0.01, 0.1, 1.0, 10.0)],
        "random_forest": [
            {"max_depth": depth, "min_samples_leaf": leaf}
            for depth in (3, 6) for leaf in (3,)
        ],
        "neural_network": [
            {"hidden_layer_sizes": layers, "alpha": alpha}
            for layers in ((32,), (64,)) for alpha in (0.01,)
        ],
    }


def oversample_minority(x: np.ndarray, y: np.ndarray, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Randomly oversample only the training-fold minority class for the MLP."""
    rng = np.random.default_rng(seed)
    classes, counts = np.unique(y, return_counts=True)
    if len(classes) != 2:
        raise ValueError("both classes must be present in every training fold")
    majority_count = int(counts.max())
    selected = []
    for label, count in zip(classes, counts):
        indices = np.flatnonzero(y == label)
        selected.append(rng.choice(indices, size=majority_count, replace=count < majority_count))
    combined = np.concatenate(selected)
    rng.shuffle(combined)
    return x[combined], y[combined]


def fit_predict(family: str, config: dict[str, Any], x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, seed: int) -> np.ndarray:
    if family == "knn_cosine":
        model = KNeighborsClassifier(n_neighbors=config["k"], metric="cosine", algorithm="brute")
        model.fit(l2_normalize(x_train), y_train)
        return model.predict(l2_normalize(x_test))
    if family == "logistic_regression":
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(C=config["C"], class_weight="balanced", max_iter=3000, random_state=seed),
        )
        model.fit(x_train, y_train)
        return model.predict(x_test)
    if family == "random_forest":
        model = RandomForestClassifier(
            n_estimators=250, max_depth=config["max_depth"], min_samples_leaf=config["min_samples_leaf"],
            class_weight="balanced_subsample", random_state=seed, n_jobs=-1,
        )
        model.fit(x_train, y_train)
        return model.predict(x_test)
    if family == "neural_network":
        sampled_x, sampled_y = oversample_minority(x_train, y_train, seed)
        model = make_pipeline(
            StandardScaler(),
            MLPClassifier(
                hidden_layer_sizes=config["hidden_layer_sizes"], alpha=config["alpha"],
                early_stopping=True, validation_fraction=0.15, n_iter_no_change=20,
                max_iter=150, random_state=seed,
            ),
        )
        model.fit(sampled_x, sampled_y)
        return model.predict(x_test)
    raise ValueError(f"unknown model family: {family}")


def select_config(family: str, candidates: list[dict[str, Any]], x: np.ndarray, y: np.ndarray, groups: np.ndarray, seed: int) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Select settings using only the outer fold's four training genes."""
    logo = LeaveOneGroupOut()
    evaluated = []
    for config_number, config in enumerate(candidates):
        prediction = np.empty(len(y), dtype=int)
        for inner_number, (train, test) in enumerate(logo.split(x, y, groups)):
            prediction[test] = fit_predict(family, config, x[train], y[train], x[test], seed + config_number * 100 + inner_number)
        result = metric_summary(y, prediction)
        evaluated.append({"config": config, **result})
    # Balanced accuracy is the primary metric; MCC breaks ties.
    best = max(evaluated, key=lambda result: (float(result["balanced_accuracy"]), float(result["mcc"])))
    return best["config"], evaluated


def json_config(config: dict[str, Any]) -> str:
    return json.dumps(config, sort_keys=True)


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def append_rows(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    write_header = not path.exists()
    with path.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        if write_header:
            writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--embeddings", default="data/multigene_evo2_embeddings.npz")
    parser.add_argument("--metadata", default="data/multigene_embedding_metadata.csv")
    parser.add_argument("--outdir", default="data/multigene_benchmark")
    parser.add_argument("--models", nargs="+", choices=sorted(configurations()), help="optionally run only selected model families; checkpoints are retained")
    args = parser.parse_args()

    x = np.load(args.embeddings)["embeddings"].astype(np.float32)
    with Path(args.metadata).open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(x) != len(rows):
        raise ValueError("embedding and metadata row counts differ")
    y = np.asarray([int(row["Target"]) for row in rows])
    groups = np.asarray([row["Gene"] for row in rows])
    if set(y) != {0, 1}:
        raise ValueError("Target must contain both 0 and 1")
    if len(set(groups)) < 3:
        raise ValueError("leave-one-gene-out validation requires at least three genes")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    outer = LeaveOneGroupOut()
    candidates = configurations()
    selected_families = args.models or list(candidates)
    outer_fields = ["Held_Out_Gene", "Model", "Selected_Config", "n", "tp", "tn", "fp", "fn", "accuracy", "balanced_accuracy", "mcc", "sensitivity", "specificity"]
    inner_fields = ["Held_Out_Gene", "Model", "Config", "n", "tp", "tn", "fp", "fn", "accuracy", "balanced_accuracy", "mcc", "sensitivity", "specificity"]
    prediction_fields = ["VariationID", "Gene", "SNP", "Canonical SPDI", "Target", "Model", "Prediction"]
    progress_outer = outdir / "progress_outer_gene_results.csv"
    progress_inner = outdir / "progress_inner_tuning_results.csv"
    progress_predictions = outdir / "progress_oof_predictions.csv"
    outer_rows: list[dict[str, Any]] = read_csv(progress_outer)
    inner_rows: list[dict[str, Any]] = read_csv(progress_inner)
    prediction_rows: list[dict[str, Any]] = read_csv(progress_predictions)
    completed_pairs = {(row["Held_Out_Gene"], row["Model"]) for row in outer_rows}
    row_index = {row["VariationID"]: index for index, row in enumerate(rows)}
    outer_predictions: dict[str, np.ndarray] = {family: np.full(len(y), -1, dtype=int) for family in candidates}
    for row in prediction_rows:
        if row["Model"] in outer_predictions and row["VariationID"] in row_index:
            outer_predictions[row["Model"]][row_index[row["VariationID"]]] = int(row["Prediction"])

    for outer_number, (train, test) in enumerate(outer.split(x, y, groups), start=1):
        held_gene = str(groups[test][0])
        print(f"Outer fold {outer_number}/5: holding out {held_gene} ({len(test)} variants)")
        for family in selected_families:
            if (held_gene, family) in completed_pairs:
                print(f"  {family}: using saved checkpoint")
                continue
            family_candidates = candidates[family]
            best_config, inner_results = select_config(family, family_candidates, x[train], y[train], groups[train], RANDOM_SEED + outer_number * 10)
            new_inner_rows = []
            for result in inner_results:
                new_inner_rows.append({
                    "Held_Out_Gene": held_gene, "Model": family, "Config": json_config(result["config"]),
                    **{key: value for key, value in result.items() if key != "config"},
                })
            prediction = fit_predict(family, best_config, x[train], y[train], x[test], RANDOM_SEED + outer_number)
            outer_predictions[family][test] = prediction
            summary = metric_summary(y[test], prediction)
            new_outer_row = {"Held_Out_Gene": held_gene, "Model": family, "Selected_Config": json_config(best_config), **summary}
            new_prediction_rows = []
            for index in test:
                row = rows[index]
                new_prediction_rows.append({
                    "VariationID": row.get("VariationID", ""), "Gene": row.get("Gene", ""), "SNP": row.get("SNP", ""),
                    "Canonical SPDI": row.get("Canonical SPDI", ""), "Target": int(y[index]), "Model": family,
                    "Prediction": int(outer_predictions[family][index]),
                })
            append_rows(progress_inner, inner_fields, new_inner_rows)
            append_rows(progress_outer, outer_fields, [new_outer_row])
            append_rows(progress_predictions, prediction_fields, new_prediction_rows)
            inner_rows.extend(new_inner_rows); outer_rows.append(new_outer_row); prediction_rows.extend(new_prediction_rows)
            print(f"  {family}: {json_config(best_config)}; balanced accuracy={summary['balanced_accuracy']:.3f}, MCC={summary['mcc']:.3f}")

    incomplete = [family for family in candidates if np.any(outer_predictions[family] < 0)]
    if incomplete:
        print(f"Checkpoint saved. Models still needing folds: {', '.join(incomplete)}")
        return
    aggregate = {family: metric_summary(y, prediction) for family, prediction in outer_predictions.items()}
    winner = max(aggregate, key=lambda family: (float(aggregate[family]["balanced_accuracy"]), float(aggregate[family]["mcc"])))
    report = {
        "n_variants": int(len(rows)), "genes": sorted(set(groups)), "embedding_dimension": int(x.shape[1]),
        "validation": "nested leave-one-gene-out", "aggregate_metrics": aggregate, "best_model": winner,
        "selection_metric": "balanced accuracy; MCC breaks ties",
    }
    (outdir / "summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for filename, data, fields in (
        ("inner_tuning_results.csv", inner_rows, inner_fields),
        ("outer_gene_results.csv", outer_rows, outer_fields),
        ("oof_predictions.csv", prediction_rows, prediction_fields),
    ):
        with (outdir / filename).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(data)
    print(f"Best pooled model: {winner}; results written to {outdir}")


if __name__ == "__main__":
    main()
