#!/bin/bash 

# === SLURM SETTINGS ===

#SBATCH --job-name=DGE-culture-donormatch
#SBATCH --time=96:00:00
#SBATCH --mem=100G
#SBATCH --output=/path/to/06_DGE_cell/comparisons/261201_NP_culture_donormatch/logs/%x/%j.out
#SBATCH --error=/path/to/06_DGE_cell/comparisons/261201_NP_culture_donormatch/logs/%x/%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32

# =======================


# === USER INPUT ========

# Set base paths - This is the filepath to your analysis directory:
ROOT=/path/to/06_DGE_cell/comparisons/261201_NP_culture_donormatch
BASE=/path/to

# =======================


# === FILE PATHS ========
CONT=/path/to/singularity-images

CONT_DGE=${CONT}/dge-pipeline-container-v2.sif
SNAKEFILE=${ROOT}/Snakefile_new
CONFIG=${ROOT}/config.yaml

# =======================

# === RUN PIPELINE ======
singularity exec --bind ${BASE},${CONT} ${CONT_DGE} \
conda run -n DGE_pipeline snakemake -s ${SNAKEFILE} --configfile ${CONFIG} --cores 64 -p --use-conda --use-singularity --rerun-incomplete

# =======================

