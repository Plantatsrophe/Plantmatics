#!/bin/bash
#SBATCH --job-name=pm_custom_indusium_margin_c
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=pm_custom_indusium_margin_c_%j.out

set -euo pipefail
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
python3 "/home/brandon/Plantmatics-v2/exports/tier2_vision_datasets/custom_indusium_margin_ciliation_vtrain_97a6dd0e89/train_gpu.py"
