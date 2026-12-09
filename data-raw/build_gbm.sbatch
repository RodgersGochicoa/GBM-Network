#!/bin/bash
#SBATCH --job-name=tcga_build
#SBATCH --output=tcga_build_%j.out
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
##SBATCH --account=YOUR_ACCOUNT       # EDIT: uncomment if your cluster requires it
##SBATCH --partition=YOUR_PARTITION   # EDIT: uncomment if your cluster requires it
#
# Usage:   sbatch data-raw/build_gbm.sbatch
# (builds TCGA-GBM; the cohort argument is kept for when LGG is enabled)

COHORT=${1:-GBM}

# ---- EDIT these lines ----
module load CONDA_MODULE_NAME          # the module you used to create the environment
GBM_ROOT=/path/to/GBM_Network       # keep the real path out of GitHub
ENV_PATH=$GBM_ROOT/envs/gbm-dashboard
# --------------------------

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$ENV_PATH"
export R_LIBS_USER=""                  # use only the shared environment's packages

export LAB_DATA_ROOT=$GBM_ROOT
cd "$GBM_ROOT" || exit 1
echo "Building TCGA-$COHORT"
Rscript data-raw/build_processed_data.R "$COHORT"
