#!/bin/bash
#SBATCH -c 32
#SBATCH --mem=96G
#SBATCH -t 24:00:00
# Add -p <partition> and -A <account> for your cluster.
# Usage: sbatch -J name sim.sbatch <revise_k.R> <N>
# Output: $OUT_BASE/c<NP_C>/<script>_N<N>/. NP_C (default 0.01) sets rho = NP_C/N;
# SIM_Q (default 200) sets the number of replicates.
: "${SIM_CODE:?export SIM_CODE=/path/to/simulation/code before sbatch}"
source "$SIM_CODE/../slurm/renv.sh"
d=${OUT_ROOT:-$OUT_BASE/c${NP_C:-0.01}}/${1%.R}_N$2${SIM_Q:+_Q$SIM_Q}
mkdir -p $d && cd $d && Rscript $SIM_CODE/$1 $2
