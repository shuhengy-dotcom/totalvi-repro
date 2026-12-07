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
| `totalvi.slurm` | Slurm job script for USC CARC Discovery (1 GPU) |
| `results/` | outputs of my run: `imputation_metrics.csv`, `summary.json`, figures |

## How to run (USC CARC Discovery)

```bash
# 1. environment (login node, once)
module purge && module load conda
conda env create -f environment.yml
conda activate totalvi-repro

# 2. download the data (login node, small files)
python run_totalvi_imputation.py --download-only

# 3. optional smoke test in an interactive GPU session
salloc --partition=gpu --gres=gpu:1 --cpus-per-task=8 --mem=32G --time=30:00 --account=<project_id>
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
- Only totalVI was run; the Seurat v3 and cTP-net baselines were not re-run.

## My result

<!-- fill in from results/summary.json and results/imputation_metrics.csv after the run -->
