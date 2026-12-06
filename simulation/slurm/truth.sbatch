#!/bin/bash
#SBATCH -c 2
#SBATCH --mem=32G
#SBATCH -t 2:00:00
# Add -p <partition> and -A <account> for your cluster.
# Recomputes het_truth.rds and pair_truth.rds in simulation/code (copies are included).
: "${SIM_CODE:?export SIM_CODE=/path/to/simulation/code before sbatch}"
source "$SIM_CODE/../slurm/renv.sh"
cd $SIM_CODE && Rscript het_truth.R
