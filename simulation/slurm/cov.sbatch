#!/bin/bash
#SBATCH -c 32
#SBATCH --mem=48G
#SBATCH -t 24:00:00
# Add -p <partition> and -A <account> for your cluster.
# Usage: sbatch -J name --array=0-<k-1> cov.sbatch <N> <replicates per task>
# Output: $OUT_BASE/c<NP_C>/coverage/. COV_B (default 500) sets the bootstrap size.
: "${SIM_CODE:?export SIM_CODE=/path/to/simulation/code before sbatch}"
source "$SIM_CODE/../slurm/renv.sh"
per=$2; from=$(( SLURM_ARRAY_TASK_ID * per + 1 )); to=$(( from + per - 1 )); [ $to -gt 200 ] && to=200
d=${OUT_ROOT:-$OUT_BASE/c${NP_C:-0.01}}/coverage${COV_B:+_B$COV_B}
mkdir -p $d && cd $d && Rscript $SIM_CODE/coverage.R $1 $from $to
