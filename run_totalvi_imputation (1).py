#!/usr/bin/env python
"""Partial reproduction of totalVI (Gayoso et al., Nat Methods 2021).

Target result: missing-protein imputation on PBMC10k + PBMC5k
(paper: Supplementary Fig. 3h,i; same analysis as Fig. 3f-h on the SLN data).

Protocol (follows the authors' scvi-tools tutorial
"Integration of CITE-seq and scRNA-seq data"):
  1. Load the authors' preprocessed PBMC10k + PBMC5k CITE-seq data.
  2. Hold out ALL proteins of PBMC5k (set to 0 -> totalVI treats them as missing).
  3. Train totalVI on RNA (both batches) + protein (PBMC10k only).
  4. Impute PBMC5k proteins by decoding as if the cells were in PBMC10k,
     background included (we compare against raw observed counts).
  5. Per protein: RMSE on the log1p scale (the paper's metric) and Pearson r.

Usage:
  python run_totalvi_imputation.py --download-only      # login node: fetch data
  python run_totalvi_imputation.py --max-epochs 2       # 2-minute smoke test
  python run_totalvi_imputation.py                      # full run (Slurm job)
"""
import argparse
import json
import os
import platform
import time

import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--data-dir", default="data", help="where the .h5ad files are cached")
    p.add_argument("--out-dir", default="results")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--n-top-genes", type=int, default=4000)
    p.add_argument("--max-epochs", type=int, default=None,
                   help="default: scvi-tools heuristic with early LR reduction")
    p.add_argument("--n-samples", type=int, default=25,
                   help="posterior samples averaged for imputation")
    p.add_argument("--download-only", action="store_true")
    return p.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.data_dir, exist_ok=True)
    os.makedirs(args.out_dir, exist_ok=True)

    import scvi  # imported here so --help works without the env

    # ---- 1. data -----------------------------------------------------------
    adata = scvi.data.pbmcs_10x_cite_seq(save_path=args.data_dir)
    print(adata)
    if args.download_only:
        print(f"Data cached in {os.path.abspath(args.data_dir)}. Done.")
        return

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scanpy as sc
    import torch
    from scipy.stats import pearsonr

    scvi.settings.seed = args.seed
    torch.set_float32_matmul_precision("high")
    t0 = time.time()

    batch = adata.obs["batch"].astype(str).values
    labels = sorted(set(batch))
    assert "PBMC10k" in labels and "PBMC5k" in labels, f"unexpected batch labels: {labels}"
    is_5k = batch == "PBMC5k"
    protein_names = list(adata.obsm["protein_expression"].columns)

    # ---- 2. hold out PBMC5k proteins ---------------------------------------
    held_out = adata.obsm["protein_expression"].loc[is_5k].copy()
    adata.obsm["protein_expression"].loc[is_5k] = np.zeros_like(held_out.values)

    sc.pp.highly_variable_genes(
        adata, batch_key="batch", flavor="seurat_v3",
        n_top_genes=args.n_top_genes, subset=True,
    )

    # ---- 3. model ----------------------------------------------------------
    scvi.model.TOTALVI.setup_anndata(
        adata, batch_key="batch", protein_expression_obsm_key="protein_expression"
    )
    model = scvi.model.TOTALVI(adata, latent_distribution="normal", n_layers_decoder=2)
    train_kwargs = {}
    if args.max_epochs is not None:
        train_kwargs["max_epochs"] = args.max_epochs
    model.train(**train_kwargs)
    epochs_run = len(model.history["elbo_train"])

    # ---- 4. imputation -----------------------------------------------------
    _, protein_means = model.get_normalized_expression(
        n_samples=args.n_samples,
        transform_batch="PBMC10k",
        include_protein_background=True,
        sample_protein_mixing=False,
        return_mean=True,
    )
    imputed = np.asarray(protein_means)[is_5k]
    observed = held_out.values.astype(float)
    assert imputed.shape == observed.shape, (imputed.shape, observed.shape)

    # observed PBMC10k proteins (the batch the model learned proteins from)
    observed_10k = adata.obsm["protein_expression"].loc[~is_5k].values.astype(float)
    # model output for the PBMC10k cells themselves (same call, their own batch)
    fitted_10k = np.asarray(protein_means)[~is_5k]
    assert fitted_10k.shape == observed_10k.shape

    # keep the raw arrays so the gap to the paper can be diagnosed without retraining
    np.savez_compressed(
        os.path.join(args.out_dir, "imputed_vs_observed.npz"),
        imputed_5k=imputed, observed_5k=observed, observed_10k=observed_10k,
        fitted_10k=fitted_10k,
        proteins=np.array([p.split("_")[0] for p in protein_names]),
    )

    # ---- 5. metrics --------------------------------------------------------
    # rmse_log1p / pearson_* are the reported metrics (unchanged from run 1).
    # The remaining columns only decompose the error:
    #   bias_log1p        mean(imputed - observed) on the log1p scale (systematic shift)
    #   rmse_centered     RMSE left after removing that shift (rmse^2 = bias^2 + centered^2)
    #   mean_log1p_*      average level of observed PBMC5k, imputed PBMC5k, observed PBMC10k
    rows = []
    for i, name in enumerate(protein_names):
        obs_log, imp_log = np.log1p(observed[:, i]), np.log1p(imputed[:, i])
        err = imp_log - obs_log
        bias = float(err.mean())
        rows.append({
            "protein": name.split("_")[0],
            "rmse_log1p": float(np.sqrt(np.mean(err ** 2))),
            "pearson_log1p": float(pearsonr(obs_log, imp_log)[0]),
            "pearson_raw": float(pearsonr(observed[:, i], imputed[:, i])[0]),
            "mean_observed_count": float(observed[:, i].mean()),
            "bias_log1p": bias,
            "rmse_centered_log1p": float(np.sqrt(np.mean((err - bias) ** 2))),
            "mean_log1p_obs_5k": float(obs_log.mean()),
            "mean_log1p_imputed_5k": float(imp_log.mean()),
            "mean_log1p_obs_10k": float(np.log1p(observed_10k[:, i]).mean()),
            # in-sample control: PBMC10k cells, whose proteins the model DID see
            "bias_log1p_10k_insample": float(
                (np.log1p(fitted_10k[:, i]) - np.log1p(observed_10k[:, i])).mean()),
            "rmse_log1p_10k_insample": float(np.sqrt(np.mean(
                (np.log1p(fitted_10k[:, i]) - np.log1p(observed_10k[:, i])) ** 2))),
            "mean_log1p_fitted_10k": float(np.log1p(fitted_10k[:, i]).mean()),
        })
    df = pd.DataFrame(rows).sort_values("rmse_log1p").reset_index(drop=True)
    df.to_csv(os.path.join(args.out_dir, "imputation_metrics.csv"), index=False)

    summary = {
        "n_cells_total": int(adata.n_obs),
        "n_cells_PBMC5k_heldout": int(is_5k.sum()),
        "n_genes": int(adata.n_vars),
        "n_proteins": len(protein_names),
        "mean_rmse_log1p": float(df["rmse_log1p"].mean()),
        "median_rmse_log1p": float(df["rmse_log1p"].median()),
        "mean_pearson_log1p": float(df["pearson_log1p"].mean()),
        "median_pearson_log1p": float(df["pearson_log1p"].median()),
        "mean_bias_log1p": float(df["bias_log1p"].mean()),
        "mean_rmse_centered_log1p": float(df["rmse_centered_log1p"].mean()),
        "mean_bias_log1p_10k_insample": float(df["bias_log1p_10k_insample"].mean()),
        "mean_rmse_log1p_10k_insample": float(df["rmse_log1p_10k_insample"].mean()),
        "seed": args.seed,
        "epochs_run": epochs_run,
        "max_epochs_arg": args.max_epochs,
        "runtime_min": round((time.time() - t0) / 60, 2),
        "scvi_tools": scvi.__version__,
        "torch": torch.__version__,
        "python": platform.python_version(),
        "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "none (CPU)",
    }
    with open(os.path.join(args.out_dir, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # ---- figure: observed vs imputed, one panel per protein ----------------
    n = len(protein_names)
    ncols = 4
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.2 * ncols, 3.0 * nrows))
    axes = np.atleast_1d(axes).ravel()
    for i, name in enumerate(protein_names):
        ax = axes[i]
        obs_log, imp_log = np.log1p(observed[:, i]), np.log1p(imputed[:, i])
        ax.scatter(obs_log, imp_log, s=2, alpha=0.3, rasterized=True)
        r = pearsonr(obs_log, imp_log)[0]
        ax.set_title(f"{name.split('_')[0]}  r={r:.2f}", fontsize=10)
        ax.set_xlabel("observed log1p")
        ax.set_ylabel("imputed log1p")
    for ax in axes[n:]:
        ax.axis("off")
    fig.suptitle("totalVI imputation of held-out PBMC5k proteins", y=1.0)
    fig.tight_layout()
    fig.savefig(os.path.join(args.out_dir, "imputed_vs_observed.png"), dpi=200)

    fig2, ax2 = plt.subplots(figsize=(6, 4))
    ax2.plot(model.history["elbo_train"].values, label="train")
    ax2.plot(model.history["elbo_validation"].values, label="validation")
    ax2.set_xlabel("epoch")
    ax2.set_ylabel("negative ELBO")
    ax2.legend()
    fig2.tight_layout()
    fig2.savefig(os.path.join(args.out_dir, "elbo.png"), dpi=200)

    print("\n===== per-protein metrics =====")
    print(df.to_string(index=False))
    print("\n===== summary =====")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
