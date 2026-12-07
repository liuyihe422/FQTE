#!/bin/bash
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 3:00:00
# Add -p <partition> and -A <account> for your cluster.
# Usage: sbatch -J vec --array=1-K vec.sbatch <task file>
# Each line of the task file: <group 1|23|45|6> <N> <q_from> <q_to>; e.g. for g in 1 23 45 6; for n in 400 800;
# for a in 1 11 ... 191: echo "$g $n $a $((a+9))". Replicates already on disk are skipped.
# Output: $OUT_BASE/c<NP_C>/<VEC_DIR>/vec<group>_N<N>_q<q>.rds. VEC_NP=svd (paper) or cols (Yihe's original weights).
: "${SIM_CODE:?export SIM_CODE=/path/to/simulation/code before sbatch}"
source "$SIM_CODE/../slurm/renv.sh"
read g n a b < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1)
d=${OUT_ROOT:-$OUT_BASE/c${NP_C:-0.01}}/${VEC_DIR:-vector}; mkdir -p $d && cd $d
Rscript -e "source(file.path(Sys.getenv('SIM_CODE'), 'vector.R'))" $g $n $a $b
