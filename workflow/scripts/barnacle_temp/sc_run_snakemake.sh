#!/bin/bash
#SBATCH --cpus-per-task=8          # CPU cores
#SBATCH --mem=300G                  # GB RAM per node
#SBATCH --time=1:00:00             # time limit
#SBATCH --output=slurmlogs/snakemake.log
#SBATCH --error=slurmlogs/snakemake.log
#SBATCH --ntasks=1


CONDA_PATH=$(conda info --base)
source "$CONDA_PATH/etc/profile.d/conda.sh"
conda activate snakemake_host

snakemake \
    --use-conda \
    --configfile config.yaml \
    -j 32 \
    --rerun-triggers mtime \
    -p
