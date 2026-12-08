# Sequence-embedding baseline for diabetes-related gene variants

## What this repository is for

This repository builds and evaluates a **simple first prediction model** for
genetic variants in diabetes-related genes. The completed first experiment
focuses on **HNF1A** and asks:

> Can a simple classifier distinguish known pathogenic from known benign HNF1A
> variants using EVO2 DNA-sequence embeddings?

This is a **variant-pathogenicity** task, not a diabetes diagnosis model. It
does not predict whether a person has diabetes or will develop diabetes.

The model takes a short DNA sequence around a variant, turns it into an EVO2
embedding, and uses cosine-similarity k-nearest neighbors (kNN) to compare it
with known HNF1A variants.

## Current result

The first HNF1A experiment evaluated 214 usable variants with five-fold
stratified cross-validation. The best tested setting was `k = 1`:

| Metric | Result |
| --- | ---: |
| Accuracy | 0.888 |
| Balanced accuracy | 0.760 |
| MCC | 0.549 |
| Sensitivity | 0.945 |
| Specificity | 0.576 |

These are initial baseline results, not clinical predictions. The model is
better at recognizing pathogenic variants than benign variants because the
dataset contains many more pathogenic labels. See
[`INITIAL_MODEL_REPORT.md`](INITIAL_MODEL_REPORT.md) for the full result and
its limitations.

## Five-gene generalization result

The follow-up experiment trained on four diabetes-related genes and evaluated
on a completely held-out fifth gene. Across 1,071 usable variants, regularized
logistic regression was the strongest tested model (balanced accuracy 0.633;
MCC 0.162). This is much weaker than the HNF1A-only result, suggesting that
the useful sequence-embedding patterns are partly gene-specific.

EVEE scored 1,004 of those variants and achieved balanced accuracy 0.868 and
MCC 0.528 at a 0.50 threshold on the shared set. See
[`MULTIGENE_MODEL_REPORT.md`](MULTIGENE_MODEL_REPORT.md) for the validation
design, graphs, and the important ClinVar-overlap limitation.

## How this relates to EVEE

This kNN model is a transparent baseline, not a replacement for EVEE. It asks
whether a variant resembles labeled HNF1A variants in EVO2 embedding space.
EVEE scores were retrieved for 206 of the 214 modeled variants. On that shared
set, EVEE had balanced accuracy 0.927 and MCC 0.712 at a 0.50 score threshold,
compared with kNN's balanced accuracy 0.746 and MCC 0.520. EVEE's continuous
score had AUROC 0.970 on the same variants.

This is a benchmark comparison against ClinVar labels, not independent clinical
validation: EVEE also provides predictions for ClinVar variants, so possible
label or training-data overlap must be acknowledged. Details are in
[`INITIAL_MODEL_REPORT.md`](INITIAL_MODEL_REPORT.md).

## Full benchmark context

The full ClinVar benchmark includes five genes involved in insulin production
and blood-sugar control:

| Gene   | Role                                               | Associated conditions                      |
| ------ | -------------------------------------------------- | ------------------------------------------ |
| GCK    | Glucose sensor in pancreatic beta cells            | GCK-MODY (a mild, stable form of diabetes) |
| HNF1A  | Transcription factor regulating beta-cell function | HNF1A-MODY                                 |
| HNF4A  | Transcription factor regulating beta-cell function | HNF4A-MODY                                 |
| KCNJ11 | Subunit of the beta-cell K-ATP channel (Kir6.2)    | Neonatal diabetes, hyperinsulinism         |
| ABCC8  | Subunit of the beta-cell K-ATP channel (SUR1)      | Neonatal diabetes, hyperinsulinism         |

## Why this matters

- **Variant interpretation affects treatment.** In monogenic diabetes the specific gene and variant often change management. For example, GCK-MODY usually needs no medication, HNF1A- and HNF4A-MODY typically respond well to sulfonylureas, and many people with K-ATP channel neonatal diabetes (KCNJ11, ABCC8) can switch from insulin to sulfonylureas. A correct pathogenic/benign call can therefore avoid misdiagnosis and unnecessary treatment.
- **Many variants remain unclassified.** In this dataset, 1,738 missense and splice-site variants are variants of uncertain significance (VUS), against 1,080 variants with a confident benign or pathogenic label. Reliable computational predictors could help prioritize VUS for follow-up.
- **Missense and splice-site variants act through different mechanisms.** Missense variants change a single amino acid. Canonical splice-site variants disrupt transcript processing, and their effect is not always visible at the protein level. Predictors may therefore perform differently on the two classes.
- **The genes cover different disease mechanisms.** GCK, HNF1A, and HNF4A cause diabetes through loss of function, while KCNJ11 and ABCC8 can cause either diabetes (gain of function) or hyperinsulinism (loss of function). This lets us check whether performance holds across genes and mechanisms.

## Project status and next steps

1. **Build a labeled five-gene ClinVar benchmark** — complete.
2. **Create an HNF1A-only dataset** — complete. HNF1A was selected because it
   has the most benign examples of any one gene in the benchmark (33), which
   makes pathogenic-versus-benign evaluation more informative.
3. **Embed HNF1A sequences with EVO2 and evaluate cosine kNN** — complete.
   The selected initial model is `k = 1`.
4. **Obtain EVEE scores for the same HNF1A variants and compare methods** —
   next step.
5. **Expand or test generalization across genes** — future work, after the
   single-gene baseline and EVEE comparison are understood.

## Dataset

Variants for GCK, HNF1A, HNF4A, KCNJ11, and ABCC8 were downloaded from ClinVar (download date: `YYYY-MM-DD`) and filtered with `prepare_evee_data.py`:

```bash
python3 prepare_evee_data.py raw/
```

### Filtering criteria

- **Genes:** GCK, HNF1A, HNF4A, KCNJ11, ABCC8. Variants listed under more than one gene are excluded.
- **Labels:** `Target = 1` for Pathogenic / Likely pathogenic, `Target = 0` for Benign / Likely benign. VUS and conflicting classifications are not in the benchmark but are kept in separate files for scoring and stratified analysis.
- **Review quality:** at least 1 ClinVar review star (single submitter or better) for the benchmark. Use `--min-stars N` to change this.
- **Variant type:** `missense` or canonical `splice-site` (splice donor/acceptor). Splice-region variants are not treated as splice-site, and records matching both types are excluded as ambiguous.
- **Duplicates:** removed by ClinVar `VariationID`.
- **Input handling:** extra trailing tabs in the ClinVar TSVs are stripped automatically.

### Results

7,374 ClinVar records were loaded and 21 duplicates removed, leaving 7,353 unique variants. **1,080 variants** passed all benchmark filters.

![Benchmark overview](data/evee_overview.png)

**Where the records went**

| Step                                                | Records   |
| --------------------------------------------------- | --------- |
| Records loaded (all files)                          | 7,374     |
| Duplicate records removed                           | 21        |
| **Unique variants**                                 | **7,353** |
| Excluded: multi-gene variant                        | 323       |
| Excluded: no clear benign/pathogenic classification | 3,055     |
| &nbsp;&nbsp;of which VUS                            | 2,162     |
| &nbsp;&nbsp;of which conflicting                    | 813       |
| &nbsp;&nbsp;of which other                          | 80        |
| Excluded: insufficient review stars                 | 72        |
| Excluded: not missense or canonical splice-site     | 2,817     |
| Excluded: ambiguous variant type                    | 6         |
| **Included in benchmark**                           | **1,080** |

Each record is counted under the first exclusion reason that applied. Details for every excluded record are in `evee_excluded.csv`.

**Benchmark by gene and variant type**

| Variant type    | Gene          | Pathogenic | Benign | Total     | % Pathogenic | AUROC / AUPRC meaningful? |
| --------------- | ------------- | ---------- | ------ | --------- | ------------ | ------------------------- |
| Missense        | GCK           | 396        | 12     | 408       | 97.1%        | Limited                   |
| Missense        | HNF1A         | 141        | 33     | 174       | 81.0%        | Yes                       |
| Missense        | HNF4A         | 72         | 12     | 84        | 85.7%        | Limited                   |
| Missense        | KCNJ11        | 44         | 13     | 57        | 77.2%        | Limited                   |
| Missense        | ABCC8         | 138        | 11     | 149       | 92.6%        | Limited                   |
| **Missense**    | **All genes** | **791**    | **81** | **872**   | **90.7%**    | **Yes**                   |
| Splice-site     | GCK           | 64         | 0      | 64        | 100.0%       | No                        |
| Splice-site     | HNF1A         | 43         | 0      | 43        | 100.0%       | No                        |
| Splice-site     | HNF4A         | 24         | 0      | 24        | 100.0%       | No                        |
| Splice-site     | ABCC8         | 75         | 2      | 77        | 97.4%        | No                        |
| **Splice-site** | **All genes** | **206**    | **2**  | **208**   | **99.0%**    | **No**                    |
| **All**         | **All genes** | **997**    | **83** | **1,080** | **92.3%**    | **Yes**                   |

"Yes" means at least 30 variants in the smaller class, "Limited" means at least 10, and "No" means fewer than 10. KCNJ11 has no canonical splice-site variants in the benchmark.

**Everything available for analysis** (all review levels, `evee_all_variants.csv`)

| Variant type | Pathogenic | Benign | VUS       | Conflicting | Other  | Total     |
| ------------ | ---------- | ------ | --------- | ----------- | ------ | --------- |
| Missense     | 805        | 81     | 1,716     | 295         | 57     | 2,954     |
| Splice-site  | 210        | 2      | 22        | 23          | 5      | 262       |
| **All**      | **1,015**  | **83** | **1,738** | **318**     | **62** | **3,216** |

ABCC8 contributes the most VUS (680 missense), followed by HNF1A (345) and GCK (280).

**Evidence level of labeled variants**

| ClinVar review level                        | Pathogenic | Benign | Total | In benchmark? |
| ------------------------------------------- | ---------- | ------ | ----- | ------------- |
| 0 stars (no criteria)                       | 18         | 0      | 18    | No            |
| 1 star (single submitter)                   | 290        | 24     | 314   | Yes           |
| 2 stars (multiple submitters, no conflicts) | 194        | 16     | 210   | Yes           |
| 3 stars (expert panel)                      | 513        | 43     | 556   | Yes           |
| 4 stars (practice guideline)                | 0          | 0      | 0     | Yes           |

### What the results mean for the future five-gene analysis

- **The missense comparison is well supported.** With 791 pathogenic and 81 benign variants, pooled AUROC and AUPRC are meaningful. Per-gene estimates are less certain: only HNF1A has at least 30 benign missense variants, so report per-gene confidence intervals (bootstrap).
- **The splice-site comparison cannot measure discrimination.** Only 2 of 208 splice-site variants are benign, so specificity, AUROC, and AUPRC are not estimable. We can report how often EVEE flags the 206 pathogenic splice-site variants (sensitivity), but a fair "missense vs. splice-site" comparison needs benign splice controls from another source, such as common gnomAD variants near splice sites, which would be a different (near-splice) set and must be labeled as such.
- **The benchmark is heavily pathogenic** (92%). A model predicting "pathogenic" for everything would score 92% accuracy, so use AUPRC, MCC, balanced accuracy, or sensitivity/specificity with confidence intervals.
- **Half of the labels come from expert panels.** 556 of 1,080 benchmark variants (51%) have 3-star review. Expert classifications can themselves rely on computational predictors, so check whether EVEE's training data overlaps with ClinVar, and compare 3-star results against lower review levels.
- **Positions are ready for domain and conservation joins.** Protein position was parsed for 871 of 872 benchmark missense variants, and none carry a splice-region consequence, so no splice-region sensitivity analysis is needed.

### Limitations of the full benchmark

- **Few benign variants.** There are 83 in total (81 missense), which limits per-gene analysis and any model trained on this data. Validate by holding out whole genes or protein regions, not random variants, because variants cluster within the same domains.
- **Disease mechanism differs by gene.** GCK, HNF1A, and HNF4A cause MODY, while ABCC8 and KCNJ11 cause both neonatal diabetes and hyperinsulinism. A pathogenic label therefore means different things across genes, so report per-gene results as well as pooled ones.
- **Label circularity.** ClinVar classifications may rely on in silico predictors or literature that overlaps with EVEE's training data.
- **Single-submitter evidence.** 314 benchmark variants rest on one star. Re-run with `--min-stars 2` as a sensitivity analysis.
- **VUS have no ground truth.** Their EVEE scores can be compared with the pathogenic and benign distributions, but they cannot be used to measure accuracy.

## Output files

Written to `data/` by default (change with `--outdir`).

| File                                     | Contents                                                                                                                       |
| ---------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------ |
| `evee_dataset.csv`                       | Benchmark: labeled variants (`SNP`, `Gene`, `Variant_Type`, `Target`, plus metadata and coordinates)                           |
| `evee_missense.csv`                      | Benchmark, missense only                                                                                                       |
| `evee_splice_site.csv`                   | Benchmark, splice-site only                                                                                                    |
| `evee_all_variants.csv`                  | All single-gene missense and splice-site variants at every class and review level, with `Class_Group` and `In_Benchmark` flags |
| `evee_vus.csv`                           | Variants of uncertain significance, for scoring                                                                                |
| `evee_excluded.csv`                      | Records left out of the benchmark, with reasons                                                                                |
| `evee_summary.csv`                       | Benchmark counts by gene, variant type, and target                                                                             |
| `evee_overview.md` / `evee_overview.png` | Results overview and figure                                                                                                    |

### HNF1A first-model files

| File | Contents |
| --- | --- |
| `hnf1a_dataset.csv` | Reproducible HNF1A-only labeled subset: 217 variants (184 pathogenic, 33 benign) |
| `hnf1a_sequences.csv` | Generated alternate-allele DNA windows; 214 usable rows after excluding unsupported/missing coordinates |
| `hnf1a_evo2_embeddings.npz` | EVO2's 4,096-value embedding matrix for the 214 usable sequences |
| `hnf1a_embedding_metadata.csv` | Metadata rows aligned with the embedding matrix |
| `hnf1a_knn_cosine_results.json` | Five-fold cross-validation metrics for the kNN model |

## Reproducing the HNF1A EVO2-kNN model

The first model focuses on **HNF1A**. Although GCK has more total variants,
HNF1A has the most benign examples of any one gene in this benchmark (33).
That makes it the most useful single-gene starting point for learning the
pathogenic-versus-benign distinction.

The pipeline is reproducible. Re-create the HNF1A subset from the complete
benchmark first:

```bash
python3 prepare_hnf1a_model_data.py
```

The HNF1A benchmark CSV contains rsIDs and genomic coordinates, but not DNA strings.
The three scripts below make a 513-base GRCh38 genomic window centered on each
alternate allele, request an EVO2 embedding for that sequence, and evaluate a
binary pathogenic (`1`) / benign (`0`) cosine-similarity kNN classifier.

Install the small dependency set once:

```bash
python3 -m pip install -r requirements.txt
```

First, use a small, balanced classifier smoke test. It fetches the GRCh38
reference base sequence from NCBI using the `Canonical SPDI` accession/position
and verifies that the reference allele agrees before substituting the alternate
allele:

```bash
python3 build_variant_sequences.py --samples-per-class 3
```

If your campus network produces an untrusted-certificate error for NCBI, and
you have explicitly accepted the risk for this public reference-sequence
download, add `--insecure`. This bypass is off by default:

```bash
python3 build_variant_sequences.py --samples-per-class 3 --insecure
```

Then create the full sequence input (NCBI requests are throttled by default):

```bash
python3 build_variant_sequences.py
```

Keep the EVO2 bearer token out of source files and shell history. Export it in
the current shell, then embed all usable HNF1A sequences:

```bash
export EVO2_API_TOKEN='your-token-here'
python3 embed_evo2.py
```

The embedding step writes a compressed matrix (`data/hnf1a_evo2_embeddings.npz`) and
matching metadata (`data/hnf1a_embedding_metadata.csv`). Rows with a sequence
fetch failure are excluded, so those two files always remain aligned.

Evaluate several `k` values with five-fold stratified cross-validation:

```bash
python3 knn_cosine.py --k 1 3 5 7 11
```

Metrics are written to `data/hnf1a_knn_cosine_results.json`. Because the benchmark is
strongly pathogenic-heavy, select models primarily by balanced accuracy and MCC
rather than ordinary accuracy. The selected initial configuration is `k = 1`.
Generated sequences, embeddings, results, and the optional `.env` secret file
are ignored by Git. The embedding script saves progress after each successful
batch, so rerunning it resumes after an API failure.

`--leave-one-gene-out` is reserved for a future multi-gene experiment and does
not apply to the HNF1A-only model.

## Retrieving EVEE scores for comparison

`fetch_evee_scores.py` queries EVEE's public search API by ClinVar
`VariationID`, retrieving only the precomputed pathogenicity score needed for
the same 214 usable HNF1A variants. It does not download EVEE's full dataset.

```bash
python3 fetch_evee_scores.py
```

The output is `data/hnf1a_evee_scores.csv`. Scores of 0.80 or higher are
stored as `pathogenic-like`, scores of 0.20 or lower as `benign-like`, and
values in between as `uncertain`, following EVEE's published website guidance.
This comparison is a benchmark comparison against ClinVar labels; it should not
be described as independent clinical validation without checking for training
or label overlap.

After generating held-out kNN predictions, compare the two models on their
shared variants:

```bash
python3 knn_cosine.py --k 1 3 5 7 11
python3 compare_evee.py --k 1
```

The comparison reports EVEE's score discrimination (AUROC and average
precision), a transparent 0.5 binary-score threshold, EVEE's published
high-confidence bands (≤0.2 and ≥0.8), and agreement with kNN. It writes
`data/hnf1a_evee_vs_knn_comparison.json` plus a per-variant comparison CSV.

## Five-gene cross-gene benchmark

The next experiment expands from HNF1A to all five genes. It tests whether a
model trained on four genes can predict a completely held-out fifth gene. This
is intentionally harder than random cross-validation and avoids letting
variants from the same gene appear in both training and test data.

`multigene_benchmark.py` uses nested leave-one-gene-out validation: model
settings are selected only within the four training genes, then evaluated once
on the held-out gene. It compares cosine kNN, class-balanced logistic
regression, class-balanced random forest, and a small regularized neural
network. Balanced accuracy and MCC—not ordinary accuracy—select the settings.

```bash
python3 build_variant_sequences.py \
  --input data/evee_dataset.csv \
  --output data/multigene_sequences.csv \
  --bulk-by-accession --insecure

export EVO2_API_TOKEN='your-token-here'
python3 embed_evo2.py \
  --input data/multigene_sequences.csv \
  --output data/multigene_evo2_embeddings.npz \
  --metadata-output data/multigene_embedding_metadata.csv

python3 multigene_benchmark.py

python3 fetch_evee_scores.py \
  --input data/multigene_embedding_metadata.csv \
  --output data/multigene_evee_scores.csv

python3 compare_multigene_evee.py

python3 plot_multigene_results.py
```

The benchmark writes selected inner-fold settings, per-gene outer-fold results,
and one held-out prediction per variant and model under
`data/multigene_benchmark/`. `compare_multigene_evee.py` then compares every
model with EVEE on exactly the variants scored by both methods.
`plot_multigene_results.py` writes overall, per-gene, tuning, and EVEE
comparison charts to `data/multigene_benchmark/figures/`.
