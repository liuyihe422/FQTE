# Input: 0–24 h heart rate and (24, 72] h peak creatinine minus pre-ICU baseline.
# Select FPC dimension by 10-fold outcome MSE CV over the 0.80–0.99 PVE bounds.
# Display taus 0.70/0.80/0.90; effect axes multiplied by 100 (raw estimates unchanged).
# Run with Rscript from any directory, or source from this dataset directory.
args <- commandArgs(trailingOnly=FALSE)
script <- sub("^--file=", "", args[grepl("^--file=",args)])
if(length(script)) {
  root <- dirname(dirname(normalizePath(script[1])))
} else {
  root <- if(dir.exists("analysis_support")) normalizePath(".") else normalizePath("..")
}
.libPaths(c(file.path(root,"cv_support/Rlib"),.libPaths()))
options(bitmapType=if(capabilities("aqua")) "quartz" else "cairo")
source(file.path(root,"analysis_support/compute.R"))
run_compute("MIMIC",root,cv_seed=7L,shared_weights=TRUE,cv_min_pve=.80,
            display_taus=c(.70,.80,.90),plot_format="pdf",bootstrap_reps=1000L,bootstrap_level=.99,
            outcome_jitter=.04,jitter_seed=20261108L,common_slope_axis=FALSE)
