# Simulation code for the FQTE paper (Section 4 and Supplement E)

This folder reruns the simulation studies with the changes listed below. The
original scripts are `revise_1.R`, `revise_23.R`, `revise_45.R`, `revise_6.R`,
`FCBPS.R` and `npFCBPS.R`. Every edit to them is marked with a `# rerun:` comment.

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
- N is a command-line argument; the number of cores comes from
  `SLURM_CPUS_PER_TASK`; the replicate count comes from `SIM_Q` (default 200).
- The slope estimates and raw weights are saved, so that the pairs, balance
  and coverage summaries can be computed without rerunning.
- The vector (grid) ridge comparison is not run.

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
| `make_tables.R <res c0.01> <res c0.1> <dir>` | LaTeX table bodies |
| `compare_c.R <out c0.1> <out c0.01>`, `text_numbers.R <res>` | numbers quoted in the text |

`results/c0.01` (main results) and `results/c0.1` (sensitivity) hold the
summary CSVs from our run.

R packages: quantreg, mvtnorm, parallel, foreach, doParallel, pbapply, openxlsx,
ggplot2. Run with R 4.5.
