# totalVI partial reproduction (TRGN 599, Module 3)

Partial reproduction of one result from:

> Gayoso A, Steier Z, et al. Joint probabilistic modeling of single-cell multi-omic
> data with totalVI. *Nat Methods* 18, 272-282 (2021). doi:10.1038/s41592-020-01050-x

## Result reproduced

**Missing-protein imputation on PBMC10k + PBMC5k** (paper: Supplementary Fig. 3h,i).
All proteins of PBMC5k are held out; totalVI is trained on RNA from both datasets
plus protein from PBMC10k only, and then predicts the PBMC5k proteins. Accuracy is
the per-protein root mean squared error on the log scale between imputed and
observed counts (the paper's metric); Pearson correlation is reported as well.

## What is in this repository

| File | Purpose |
|---|---|
| `run_totalvi_imputation.py` | the one script that was run |
| `environment.yml` | conda environment (scvi-tools 1.4.2) |
| `totalvi.slurm` | Slurm job script for USC CARC Discovery (CPU, 16 cores) |
| `results/` | outputs of my run: `imputation_metrics.csv`, `summary.json`, figures |

## How to run (USC CARC Discovery)

```bash
# 1. environment (login node, once)
module purge && module load conda
conda env create -f environment.yml
conda activate totalvi-repro

# 2. download the data (login node, small files)
python run_totalvi_imputation.py --download-only

# 3. optional smoke test in an interactive session
salloc --partition=main --cpus-per-task=16 --mem=32G --time=30:00 --account=<project_id>
python run_totalvi_imputation.py --max-epochs 2 --out-dir results_smoke

# 4. full run
sbatch totalvi.slurm
```

## Data and code provenance

- Data: 10x Genomics PBMC10k and PBMC5k CITE-seq (TotalSeq-B), in the filtered form
  released by the authors and loaded with `scvi.data.pbmcs_10x_cite_seq()`.
- Code: the authors' released implementation in `scvi-tools`, following their tutorial
  "Integration of CITE-seq and scRNA-seq data". No model code was modified.

## Deviations from the paper's protocol

- scvi-tools 1.4.2 instead of the 2020 code base used for the paper.
- Normal latent distribution and a 2-layer decoder (tutorial settings); the paper
  describes a logistic-normal latent prior.
- One training run with seed 0; the paper's SLN analysis averaged 30 runs with
  resampled training sets.
- Run on CPU, not GPU.
- Only totalVI was run; the Seurat v3 and cTP-net baselines were not re-run.

## My result

Three runs with seed 0 on USC CARC Discovery (`main` partition, 16 CPU cores, scvi-tools 1.4.2,
PyTorch 2.15.0, Python 3.12.16, 333 epochs) gave identical metrics.

| Metric (14 proteins, 3,994 held-out PBMC5k cells) | Paper (digitised, Supp. Fig. 3i) | This run |
|---|---|---|
| Mean RMSLE, totalVI | 1.84 | **2.65** |
| Mean Pearson r, log scale | not reported | 0.74 |

The published values were **not** reproduced: the error is higher for every protein (by 0.52-0.94).
92% of the squared error is a constant shift. The shift is the sum of the scale difference between the
two datasets (mean 1.36 log units) and a uniform offset of the model output (mean 1.17) that is also
present on PBMC10k cells whose proteins the model saw; on the count scale the output is 2.57-2.78x
the observed mean for all 14 proteins. This is consistent with scvi-tools issue #4022
(`get_normalized_expression` omits the learned protein capture-efficiency term), which was not
confirmed directly because the trained model was not saved.

Per-protein values: `results/imputation_metrics.csv`; run metadata: `results/summary.json`.
The reported columns are `rmse_log1p` and `pearson_log1p`; the other columns are diagnostics.

Note for CARC users: the generic `--gres=gpu:1` request can return a Tesla P100, which current
PyTorch builds do not support; the Slurm file therefore runs on CPU.
