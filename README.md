# SpaR2

## Identifying low-abundance clusters in spatial transcriptomics using neighborhood connectivity and spatial ranks

SpaR2 detects low-abundance clusters in spatial transcriptomics by combining expression-neighborhood connectivity with spatial ranks. The public entry point is `scripts/run_spar2.R`; the implementation is preserved in `src/R` and `src/cpp`.

Project repository: https://github.com/LHQ37/SpaR2

## Installation

From the repository root, create and activate the Conda environment.

```bash
conda env create -f environment.yml
conda activate spar2
```

## Dependencies

The core workflow requires R (4.1–4.3), Seurat 4, SeuratObject 4, Rcpp, RcppArmadillo, and a C++ compiler. Python dependencies are not required for the core workflow.

## Quick start

Create a small synthetic input and run SpaR2:

```bash
mkdir -p data outputs/example
Rscript examples/make_example.R data/example_counts.rds data/example_metadata.csv
Rscript scripts/run_spar2.R \
  --counts data/example_counts.rds \
  --metadata data/example_metadata.csv \
  --dataset synthetic_example \
  --output outputs/example
```

The synthetic example contains four groups of 100, 60, 31 and 9 spots. It demonstrates the input and output formats. The end-to-end test also runs an 8-spot case. At 200 spots, only groups of up to 8 spots are eligible for protection during refinement. The 9-spot group may merge with another cluster, and its recovery has varied across environments. The test reports the scores without requiring a particular F1.

## Input format

The counts file is an RDS containing a genes-by-spots matrix (dense or sparse) with unique spot IDs in `colnames`. The metadata CSV must contain unique `cid`, numeric `x`, and numeric `y` columns in any order. The optional `class` column supplies reference labels for evaluation after clustering. The clustering algorithm does not use these labels.

## Parameters

The formal defaults are recorded in `configs/default_parameters.csv`:

| Parameter | Default |
|---|---:|
| `alpha` | 0.7 |
| `spatial_k` | 5 |
| `expression_k` | 20 |
| `q_k` | 6 |
| `seed` | 20261021 |
| `rare_threshold` | 0.05 (labels below 5%) |

The command-line interface permits `--alpha`, `--spatial-k`, and `--seed` overrides. Other method parameters remain in the source-level defaults for reproducibility.

## Output format

| File | Contents |
|---|---|
| `spar2_predictions.csv` | Spot IDs, cluster assignments, Q, Q1 and optional reference labels |
| `spar2_parameters.csv` | Parameters used for the run |
| `spar2_cluster_summary.csv` | Cluster sizes, fractions and low-abundance flags |
| `spar2_metrics.csv` | Spot-level scores, written only when `class` is supplied |

The cluster summary flags predicted clusters containing strictly fewer than 5% of all spots, without reference labels. For evaluation, reference groups below 5% of annotated spots count as rare. Each cluster receives its most frequent reference label, with ties resolved by the first label in sorted order. F1 measures the recovery of rare reference groups under this mapping.

Use a fresh output directory for each run to avoid retaining metrics from a previous labeled run.

## Reproducibility

The default seed is `20261021`. Record `sessionInfo()` and package versions when comparing results across systems. This repository contains the core implementation and synthetic examples. It excludes raw and patient-derived data and the full study analysis workflows.

Run the release checks with:

```bash
Rscript tests/smoke_test.R
Rscript tests/e2e_test.R
```

## Citation

Please cite:

> Identifying low-abundance clusters in spatial transcriptomics using neighborhood connectivity and spatial ranks.

Author and publication details are pending.

## Licensing

The authors have not yet selected a license for original SpaR2 code. See [Third-party notices](THIRD_PARTY_NOTICES.md) for component attribution and license terms.

## Acknowledgements

We acknowledge the R, Seurat, Rcpp, and RcppArmadillo communities.

## Repository layout

```text
SpaR2/
├── configs/              # Formal defaults
├── examples/             # Synthetic input generator and metadata example
├── scripts/              # Public command-line entry point
├── src/R/                # Core R implementation
├── src/cpp/              # C++ voting routine
├── tests/                # Syntax, boundary, and end-to-end checks
├── LICENSE.RareQ
└── THIRD_PARTY_NOTICES.md
```
