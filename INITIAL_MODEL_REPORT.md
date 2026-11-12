# Initial HNF1A EVO2-kNN model report

## Goal

This first experiment asks a narrow question:

> Can a simple classifier use EVO2 sequence embeddings to distinguish known
> pathogenic variants from known benign variants in HNF1A?

This is a **variant-pathogenicity** task. It does not predict whether a person
has diabetes or will develop diabetes. It predicts whether an HNF1A variant
looks more like ClinVar HNF1A variants already labeled pathogenic or benign.

## Dataset

The complete benchmark is `data/evee_dataset.csv`. It contains 1,080 ClinVar
variants from `GCK`, `HNF1A`, `HNF4A`, `KCNJ11`, and `ABCC8`. The first model
uses the reproducibly filtered `data/hnf1a_dataset.csv` subset: 217 HNF1A
variants (184 pathogenic and 33 benign).

HNF1A was chosen for the first single-gene model because it has the most
benign examples of any individual gene in this benchmark (33). This matters
because a classifier needs examples of both classes; a gene with many total
variants but very few benign variants can appear accurate simply by predicting
"pathogenic" for every variant.

- `Target = 1`: pathogenic or likely pathogenic
- `Target = 0`: benign or likely benign

The evaluated HNF1A set is imbalanced (181 pathogenic and 33 benign usable
variants). For that reason, balanced accuracy and MCC are more informative than
raw accuracy.

## Method

1. `build_variant_sequences.py` reads the `Canonical SPDI` genomic variant
   representation and downloads a 513-base GRCh38 reference window from NCBI.
   It checks the reference allele, replaces it with the alternate allele, and
   saves the resulting variant sequence.
2. `embed_evo2.py` sends the variant sequences to the EVO2 embedding API in
   batches of at most four sequences. EVO2 returns one 4,096-number embedding
   for each sequence.
3. `knn_cosine.py` normalizes those embeddings and applies k-nearest neighbors
   (kNN) using cosine similarity. A held-out variant is assigned the majority
   label among its nearest embedded training sequences.

All scripts are reproducible. The API token is read from the `EVO2_API_TOKEN`
environment variable and is not written to an output file.

## HNF1A result

The full HNF1A sequence-building step produced usable EVO2 inputs for 214 of
the 217 HNF1A rows. Two deletion variants are outside the first script's
substitution-only scope, and one variant did not have a usable SPDI coordinate.
The final evaluated set therefore contained 181 pathogenic and 33 benign
variants.

I evaluated kNN using five-fold stratified cross-validation. Each test fold was
held out while the remaining folds supplied the nearest neighbors.

| k | Accuracy | Balanced accuracy | MCC |
| ---: | ---: | ---: | ---: |
| 1 | 0.888 | 0.760 | 0.549 |
| 3 | 0.883 | 0.720 | 0.504 |
| 5 | 0.869 | 0.700 | 0.449 |
| 7 | 0.864 | 0.684 | 0.422 |
| 11 | 0.841 | 0.547 | 0.168 |

`k = 1` performed best on both balanced accuracy and MCC, so it is the initial
model selected for this experiment. Its confusion-matrix counts were:

- True positives: 171
- True negatives: 19
- False positives: 14
- False negatives: 10

For `k = 1`, sensitivity was 0.945 and specificity was 0.576. The model is
better at recognizing pathogenic variants than benign variants, which is not
surprising because pathogenic variants outnumber benign variants in the
benchmark. Raw accuracy alone would be misleading: predicting "pathogenic" for
every variant would already achieve about 84.6% accuracy, whereas the selected
model reaches 88.8% accuracy and a balanced accuracy of 76.0%.

This is an encouraging first result, but it only evaluates HNF1A variants and
does not establish that the method generalizes to other genes, populations, or
clinical diagnosis.

## Reproduce the full experiment

```bash
python3 -m pip install -r requirements.txt
export EVO2_API_TOKEN='your-token-here'
python3 prepare_hnf1a_model_data.py
python3 build_variant_sequences.py --insecure
python3 embed_evo2.py
python3 knn_cosine.py --k 1 3 5 7 11
```

`--insecure` is only needed on this network because its NCBI connection has an
untrusted local certificate. The option is off by default.

The final metrics are saved in `data/hnf1a_knn_cosine_results.json`. Generated
outputs are excluded from Git on purpose, so they may not appear in a
source-control file list even though they are present in the `data/` folder.

## EVEE comparison

This first model does not yet use EVEE scores. Once an EVEE prediction/score
table is available for the same variants, both EVO2-kNN and EVEE can be
compared against the same ClinVar `Target` labels. That would answer: "Which
method better distinguishes known pathogenic from known benign variants in
these diabetes-related genes?"
