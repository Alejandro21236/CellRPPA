#!/bin/bash
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --job-name=vit_rppa
#SBATCH --nodes=1
#SBATCH --gres=gpu:1
#SBATCH --time=80:00:00
#SBATCH --output=vit_rppa.out
#SBATCH --error=vit_rppa.err

set -euo pipefail

# -------------------------
# MODULES / ENVIRONMENT
# -------------------------
module load miniconda3
module load cuda/11.8.0

conda activate YOUR_CONDA_ENV

# -------------------------
# PATH CONFIGURATION
# -------------------------
# Root working directory
WORKDIR="/path/to/project/root"

# Python training script
SCRIPT="rppa_vit2.py"

# Input data
PATCHES_DIR="/path/to/patches/BRCA/20x"
LABELS_CSV="/path/to/labels/rppa_brca_pathway_scores_with_caseid.csv"

# Output directory
OUTROOT="/path/to/output/ViT_RPPA_cascades"

# -------------------------
# ENV VARS
# -------------------------
export CUDA_VISIBLE_DEVICES=0

# -------------------------
# SETUP
# -------------------------
mkdir -p "${OUTROOT}"
cd "${WORKDIR}"

# -------------------------
# TRAINING
# -------------------------
srun -u python "${SCRIPT}" \
  --patches_dir "${PATCHES_DIR}" \
  --labels_csv "${LABELS_CSV}" \
  --out_dir "${OUTROOT}" \
  --epochs 25 \
  --folds 5 \
  --batch_size 1 \
  --max_patches 64 \
  --lr 1e-4 \
  --weight_decay 0.05 \
  --freeze_blocks 3 \
  --seed 42 \
  --target_cols "pi3k_akt,mtor,ddr,emt,apoptosis"

echo "Training complete."

