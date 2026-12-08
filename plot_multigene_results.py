#!/usr/bin/env python3
"""Create publication-ready comparison plots for the multi-gene benchmark."""

from __future__ import annotations

import argparse
import csv
import json
import os
import tempfile
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
cache_dir = Path(tempfile.gettempdir()) / "bioinformatics-project-matplotlib"
cache_dir.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(cache_dir))

import matplotlib.pyplot as plt
import numpy as np


COLORS = {"knn_cosine": "#4C78A8", "logistic_regression": "#59A14F", "random_forest": "#F28E2B", "neural_network": "#B279A2", "EVEE": "#E15759"}
LABELS = {"knn_cosine": "Cosine kNN", "logistic_regression": "Logistic regression", "random_forest": "Random forest", "neural_network": "Neural network", "EVEE": "EVEE"}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def save(fig: plt.Figure, path: Path) -> None:
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark-dir", default="data/multigene_benchmark")
    args = parser.parse_args()
    benchmark = Path(args.benchmark_dir)
    summary = json.loads((benchmark / "summary.json").read_text(encoding="utf-8"))
    outer = read_csv(benchmark / "outer_gene_results.csv")
    tuning = read_csv(benchmark / "inner_tuning_results.csv")
    figures = benchmark / "figures"
    figures.mkdir(parents=True, exist_ok=True)

    models = list(summary["aggregate_metrics"])
    x = np.arange(len(models)); width = 0.36
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ba = [summary["aggregate_metrics"][model]["balanced_accuracy"] for model in models]
    mcc = [summary["aggregate_metrics"][model]["mcc"] for model in models]
    bars1 = ax.bar(x - width / 2, ba, width, label="Balanced accuracy", color=[COLORS[m] for m in models])
    bars2 = ax.bar(x + width / 2, mcc, width, label="MCC", color=[COLORS[m] for m in models], alpha=0.45)
    ax.set_xticks(x, [LABELS[m] for m in models], rotation=18, ha="right")
    ax.set_ylim(0, 1); ax.set_ylabel("Score")
    ax.set_title("Nested leave-one-gene-out model comparison")
    ax.legend()
    for bars in (bars1, bars2): ax.bar_label(bars, fmt="%.3f", padding=2, fontsize=8)
    save(fig, figures / "overall_model_comparison.png")

    genes = sorted({row["Held_Out_Gene"] for row in outer})
    fig, ax = plt.subplots(figsize=(9, 5))
    width = 0.8 / len(models)
    for number, model in enumerate(models):
        values = []
        for gene in genes:
            row = next(r for r in outer if r["Held_Out_Gene"] == gene and r["Model"] == model)
            values.append(float(row["balanced_accuracy"]))
        ax.bar(np.arange(len(genes)) - 0.4 + width / 2 + number * width, values, width, label=LABELS[model], color=COLORS[model])
    ax.set_xticks(np.arange(len(genes)), genes)
    ax.set_ylim(0, 1); ax.set_ylabel("Balanced accuracy")
    ax.set_title("Performance on each held-out gene")
    ax.legend(fontsize=8, ncol=2)
    save(fig, figures / "per_gene_balanced_accuracy.png")

    grouped: dict[str, dict[str, list[float]]] = defaultdict(lambda: defaultdict(list))
    for row in tuning:
        grouped[row["Model"]][row["Config"]].append(float(row["balanced_accuracy"]))
    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for ax, model in zip(axes.flat, models):
        entries = sorted(((config, np.mean(values)) for config, values in grouped[model].items()), key=lambda item: item[0])
        labels = [config.replace('"', '').replace('{', '').replace('}', '') for config, _ in entries]
        values = [value for _, value in entries]
        ax.bar(range(len(values)), values, color=COLORS[model])
        ax.set_title(LABELS[model]); ax.set_ylim(0, 1); ax.set_ylabel("Inner-validation balanced accuracy")
        ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right", fontsize=7)
    save(fig, figures / "parameter_tuning_summary.png")

    evee_path = benchmark / "evee_comparison.json"
    if evee_path.exists():
        evee = json.loads(evee_path.read_text(encoding="utf-8"))
        comparison_models = list(evee["models"])
        labels = [LABELS[m] for m in comparison_models] + ["EVEE"]
        ba = [evee["models"][m]["metrics"]["balanced_accuracy"] for m in comparison_models] + [evee["evee"]["binary_at_0_5"]["balanced_accuracy"]]
        mcc = [evee["models"][m]["metrics"]["mcc"] for m in comparison_models] + [evee["evee"]["binary_at_0_5"]["mcc"]]
        colors = [COLORS[m] for m in comparison_models] + [COLORS["EVEE"]]
        x = np.arange(len(labels)); width = 0.36
        fig, ax = plt.subplots(figsize=(8, 4.8))
        b1 = ax.bar(x - width / 2, ba, width, label="Balanced accuracy", color=colors)
        b2 = ax.bar(x + width / 2, mcc, width, label="MCC", color=colors, alpha=0.45)
        ax.set_xticks(x, labels, rotation=18, ha="right"); ax.set_ylim(0, 1); ax.set_ylabel("Score")
        ax.set_title("Held-out models compared with EVEE")
        ax.legend()
        for bars in (b1, b2): ax.bar_label(bars, fmt="%.3f", padding=2, fontsize=8)
        save(fig, figures / "evee_model_comparison.png")


if __name__ == "__main__":
    main()
