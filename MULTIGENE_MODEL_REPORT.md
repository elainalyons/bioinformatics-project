# Five-gene EVO2 model report

## Question

Can a model trained on four diabetes-related genes predict pathogenicity for a
completely held-out fifth gene?

This is a harder and more realistic generalization question than the earlier
HNF1A-only experiment. It remains a variant-pathogenicity benchmark, not a
diabetes diagnosis model.

## Data and validation design

The full benchmark contained 1,080 ClinVar variants across `ABCC8`, `GCK`,
`HNF1A`, `HNF4A`, and `KCNJ11`. Five variants lacked a usable SPDI coordinate
and four were unsupported deletion variants, leaving 1,071 variants with EVO2
embeddings:

- 988 pathogenic / likely pathogenic
- 83 benign / likely benign

The evaluation used **nested leave-one-gene-out validation**. In each of five
outer folds, all variants from one gene were held out. Model settings were
chosen using only the other four genes, then evaluated once on the held-out
gene. Thus, no variant from the test gene was used in training or parameter
selection.

## Models compared

- cosine-similarity kNN (`k` selected from 1, 3, 5, 7, 11)
- class-balanced, L2-regularized logistic regression (`C` selected from 0.01,
  0.1, 1, 10)
- class-balanced random forest (depth 3 or 6; minimum leaf size 3)
- small neural network (32 or 64 hidden units; L2 regularization 0.01;
  training-fold oversampling only)

Balanced accuracy was the selection metric, with MCC used to break ties. These
metrics are more appropriate than ordinary accuracy because 92% of the usable
variants are pathogenic.

## Results

| Model | Accuracy | Balanced accuracy | MCC |
| --- | ---: | ---: | ---: |
| Cosine kNN | 0.855 | 0.535 | 0.065 |
| Logistic regression | 0.740 | **0.633** | **0.162** |
| Random forest | 0.885 | 0.524 | 0.057 |
| Neural network | 0.628 | 0.451 | -0.056 |

Logistic regression was the strongest cross-gene model, but its result is
modest. Random forest and kNN achieved higher ordinary accuracy mainly by
predicting pathogenic for most variants; their low specificity caused low
balanced accuracy and MCC.

The cross-gene result is substantially weaker than the HNF1A-only kNN result
(balanced accuracy 0.760; MCC 0.549). This suggests that the pathogenicity
patterns represented by these embeddings are at least partly gene-specific.
Poor cross-gene generalization is therefore a meaningful finding rather than a
failure of the experiment.

## EVEE comparison

EVEE supplied scores for 1,004 of the 1,071 modeled variants. On this shared
set, EVEE had AUROC 0.931 and average precision 0.993. At a 0.50 score
threshold, EVEE had balanced accuracy 0.868 and MCC 0.528, higher than every
cross-gene model in this benchmark.

This is not independent clinical validation. EVEE publishes precomputed scores
for ClinVar variants, while the labels here also come from ClinVar; possible
training or label overlap must be acknowledged. A stronger future validation
would use ClinVar variants added after EVEE's release or independent functional
assay data.

## Figures

- `data/multigene_benchmark/figures/overall_model_comparison.png`
- `data/multigene_benchmark/figures/per_gene_balanced_accuracy.png`
- `data/multigene_benchmark/figures/parameter_tuning_summary.png`
- `data/multigene_benchmark/figures/evee_model_comparison.png`

## Reproducing the result

```bash
python3 -m pip install -r requirements.txt
python3 multigene_benchmark.py
python3 fetch_evee_scores.py \
  --input data/multigene_embedding_metadata.csv \
  --output data/multigene_evee_scores.csv
python3 compare_multigene_evee.py
python3 plot_multigene_results.py
```
