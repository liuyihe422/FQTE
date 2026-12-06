# Environment for the Slurm scripts. Edit for your cluster.
# SIM_CODE must point to simulation/code (the R scripts source files from it).
# module load r            # load R if your cluster uses modules
# SIM_CODE is exported before sbatch (sbatch passes the environment to the job).
export OUT_BASE=${OUT_BASE:-$PWD/out}
# export R_LIBS_USER=...   # library with the packages listed in ../README.md
