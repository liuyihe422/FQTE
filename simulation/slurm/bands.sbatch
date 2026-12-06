#!/bin/bash
#SBATCH -c 32
#SBATCH --mem=32G
#SBATCH -t 2:00:00
# Add -p <partition> and -A <account> for your cluster.
# Usage: sbatch bands.sbatch <N>   (one dataset, B = 1000, 95% bands; plot with plot_bands.R)
: "${SIM_CODE:?export SIM_CODE=/path/to/simulation/code before sbatch}"
source "$SIM_CODE/../slurm/renv.sh"
d=$OUT_BASE/c0.01/figures; mkdir -p $d && cd $d && NO_PLOT=1 Rscript $SIM_CODE/slope_bands.R $1 1 1000 0.95
