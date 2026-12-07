# Simulation code for the FQTE paper (Section 4 and Supplement E)

This folder reruns the simulation studies with the changes listed below. The
original scripts are `revise_1.R`, `revise_23.R`, `revise_45.R`, `revise_6.R`,
`FCBPS.R` and `npFCBPS.R`. Every edit to them is marked with a `# rerun:` comment;
the second round of changes (v2, 2026-12-07) is marked `# rerun v2:`.

## Changes from the original scripts

- `npFCBPS.R`: the empirical log-likelihood is `sum(log(w))` (the sign is fixed),
  lambda is searched over [0, 1], and the inner optimizer gets the analytic
  gradient. Without the gradient, BFGS often stopped before the weights summed
  to n, and the lambda search was erratic.
- Tuning parameter: rho = c/N with c = 0.01 (env `NP_C`; the sensitivity run used
  0.1). Because rho is proportional to 1/N, the selected lambda does not shrink as
  N grows; c = 0.01 gives lambda of about 0.01 to 0.025.
- Heteroscedastic truth: the conditional quantile is not linear in x, so the true
  slope is the population check-loss minimizer when x is independent of C,
  computed by Monte Carlo (`het_truth.R`, 10^6 draws, common random numbers). The
  pair truths under heteroscedastic errors are Monte Carlo quantile differences
  (4 x 10^6 draws). `het_truth.rds` and `pair_truth.rds` are included.
- Setting 6: A1 is scaled by its population SD, sqrt(2.5), instead of the sample SD.
- v2: in Settings 2-5, W2 and W3 have variance 0.5 (sd sqrt(0.5); was sd 0.5).
- v2: in Setting 6, A2-A6 are bimodal (were normal): `r_bimodal(N) * sqrt(lambda_k/5)`,
  the same mixture 0.5 N(-2,1) + 0.5 N(2,1) used for C, rescaled to variance lambda_k,
  independent of C. C still affects the scores only through A1. (The mixture
  N(+-sqrt(lambda/2), lambda/2) in the earlier draft of the paper is flat-topped,
  not bimodal, because its component means are one SD from zero.)
- N is a command-line argument; the number of cores comes from
  `SLURM_CPUS_PER_TASK`; the replicate count comes from `SIM_Q` (default 200).
- The slope estimates and raw weights are saved, so that the pairs, balance
  and coverage summaries can be computed without rerunning.
- v2: the vector (grid) comparison is run again (`vector.R`, adapted from
  `simu_vector_all.R`; ridge quantile regression and weight code unchanged). Each
  replicate uses exactly the data of the functional run (same generators, order
  and seed), the rerun `npFCBPS.R`, and rho = NP_C/N in every setting.
  Nonparametric weights: `vector_np_weights` in `simu_vector_all.R` keeps the
  first rank(X) = 6 grid columns returned by `qr()`, i.e. t = 0 to 0.1. These
  columns are nearly collinear, so balancing them leaves the FPC scores
  unbalanced (weighted correlation of A1 with C1 about 0.55, against 0.72
  unweighted) and the slope bias is about that of no weighting. The paper uses
  `VEC_NP=svd`: both weighting methods balance the whitened treatment (the
  nonzero singular directions of X, which the parametric vector weights already
  use). `VEC_NP=cols` reproduces the original weights; its results are in
  `results/c0.01/vector_cols`.

## Pipeline

Set `SIM_CODE` to the absolute path of `simulation/code`, then submit from the
folder that should hold the output (`out/` by default):

```
export SIM_CODE=/path/to/simulation/code
sbatch ../slurm/truth.sbatch                      # optional: recompute the truths
for s in revise_1.R revise_23.R revise_45.R revise_6.R; do
  for n in 400 800; do sbatch -J ${s%.R}_$n ../slurm/sim.sbatch $s $n; done
done
sbatch --array=0-19 ../slurm/cov.sbatch 400 10     # bootstrap coverage, 500 draws
sbatch --array=0-19 ../slurm/cov.sbatch 800 10
sbatch ../slurm/bands.sbatch 400; sbatch ../slurm/bands.sbatch 800
# vector method (c = 0.01): 160 tasks of 10 replicates each
for g in 1 23 45 6; do for n in 400 800; do for a in $(seq 1 10 191); do echo "$g $n $a $((a+9))"; done; done; done > vec_tasks.txt
VEC_NP=svd sbatch --array=1-160 ../slurm/vec.sbatch $PWD/vec_tasks.txt
```

Summaries (run in R after the jobs finish; `<out>` is `out/c0.01`):

| Script | Output |
|---|---|
| `collect.R <out>` | `ise_tables.csv`: MISE, AISE and ISB for Settings 1-6 |
| `pairs_tables.R <out>` | `pairs_table.csv`, `coverage_table.csv`: bias, variance, RMSE for Pairs 1-4 |
| `coverage_levels.R <out>` | `coverage_levels.csv`: 90/95/99% normal and percentile coverage |
| `balance.R <out>` | `balance_long.csv`, `weights_summary.csv`: F-statistics, ESS, max weight, lambda |
| `fstat_figure.R <balance_long.csv> <dir>` | F-statistic boxplots |
| `plot_bands.R <rds dir> <dir>` | slope bootstrap band figures |
| `vector_tables.R <dir with vec*.rds>` | `vector_slope.csv` (MedSE, MSE, SB), `vector_pairs.csv`, `vector_diag.csv` |
| `make_tables.R <res c0.01> <res c0.1> <dir>` | LaTeX table bodies (vector columns if `vector_*.csv` are in `<res c0.01>`) |
| `compare_c.R <out c0.1> <out c0.01>`, `text_numbers.R <res>` | numbers quoted in the text |

`results/c0.01` (main results) and `results/c0.1` (sensitivity) hold the
summary CSVs from our v2 run (Settings 2-6 rerun; Setting 1 and the coverage run
are unchanged from the first rerun).

R packages: quantreg, mvtnorm, parallel, foreach, doParallel, pbapply, openxlsx,
ggplot2, kernlab (vector method). Run with R 4.5.
