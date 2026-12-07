#!/bin/bash
#SBATCH --job-name=totalvi
#SBATCH --account=sli68423_1965
#SBATCH --partition=main
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=totalvi_%j.out

module purge
module load conda
eval "$(conda shell.bash hook)"
conda activate totalvi-repro

cd "$SLURM_SUBMIT_DIR"
$HOME/.conda/envs/totalvi-repro/bin/python run_totalvi_imputation.py --data-dir data --out-dir results --seed 0
