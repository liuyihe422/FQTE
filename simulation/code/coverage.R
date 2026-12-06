# Bootstrap intervals for the FQTE of Pairs 1-4 (homoscedastic Setting 1,
# PVE = PVE* = 0.95). The bootstrap draws are saved, and coverage_levels.R
# computes coverage at 90%, 95% and 99% from them (the paper reports 95%).
#
# For each replicate q, the data are generated exactly as in revise_1.R
# (set.seed(2025 + q)), so replicate q here is replicate q of the main run.
# L is chosen on the full sample and held fixed in the bootstrap samples.
# Each bootstrap sample (pairs bootstrap: rows resampled) re-estimates the FPCA,
# both sets of weights and the quantile regressions.
# The 99% normal (estimate +/- z_{0.995} * bootstrap SD) and percentile
# intervals are also stored for every method.
#
# Usage: Rscript coverage.R N q_from q_to   (writes cov_N<N>_q<q>.rds to the cwd)

suppressMessages({library(mvtnorm); library(quantreg); library(parallel)})
code <- Sys.getenv("SIM_CODE", ".")
source(file.path(code, "FCBPS.R")); source(file.path(code, "npFCBPS.R"))
grab <- function(f, names) {
  env <- new.env()
  for (e in parse(file.path(code, f)))
    if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") &&
        as.character(e[[2]])[1] %in% names) eval(e, env)
  env
}
e1 <- grab("revise_1.R", c("getFPC", "getC_ln", "getX", "getY_quantile", "FPCA"))
pt <- readRDS(file.path(code, "pair_truth.rds"))

args <- as.integer(commandArgs(trailingOnly = TRUE))
N <- args[1]; qs <- args[2]:args[3]
B <- as.integer(Sys.getenv("COV_B", 500))
cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", 1))
P <- 6; tgrid <- 0:50/50; taus <- c(0.25, 0.5, 0.75); pve <- 0.95
trap <- c(0.5, rep(1, length(tgrid) - 2), 0.5) / (length(tgrid) - 1)
dmat <- sapply(pt$pairs, function(p) drop(e1$getX(matrix(p$x1 - p$x2, 1), tgrid)$X))  # 51 x 4

fpca_L <- function(X, L) {           # Yihe's FPCA with L fixed
  dX <- sweep(X, 2, colMeans(X))
  ev <- eigen(cov(dX), symmetric = TRUE)
  efn <- ev$vectors[, 1:L, drop = FALSE] * sqrt(ncol(X))
  list(scr = dX %*% efn / ncol(X), efn = efn)
}

# FQTE estimates for one sample: array [pair, tau, method]
fit_one <- function(X, Y, conf, L) {
  f <- fpca_L(X, L)
  w <- list(u = rep(1 / nrow(X), nrow(X)),
            para = FCBPS(f$scr, conf)$weights,
            np = npFCBPS.Functional(f$scr, conf, rho = as.numeric(Sys.getenv("NP_C", "0.01")) / nrow(X))$w)
  out <- array(NA, c(4, 3, 3), dimnames = list(names(pt$pairs), taus, names(w)))
  for (m in names(w)) for (j in seq_along(taus)) {
    b <- coef(rq(Y ~ f$scr, tau = taus[j], weights = w[[m]]))[-1]
    out[, j, m] <- colSums(drop(f$efn %*% b) * dmat * trap)
  }
  out
}

for (q in qs) {
  t0 <- Sys.time()
  set.seed(2025 + q)                                   # as in revise_1.R single_simulation
  C <- rmvnorm(N, mean = rep(0, P), sigma = diag(P))
  FPC <- e1$getFPC(C)$A
  conf <- e1$getC_ln(C)$C
  X <- e1$getX(FPC, tgrid = tgrid)$X
  Y <- e1$getY_quantile(FPC, conf, taus = taus)$Y
  L <- e1$FPCA(X, pve = pve)$L
  est <- fit_one(X, Y, conf, L)

  set.seed(100000 + q)
  idx <- replicate(B, sample.int(N, N, replace = TRUE))  # drawn up front: results do not depend on cores
  boot <- mclapply(seq_len(B), function(b) {
    i <- idx[, b]
    tryCatch(fit_one(X[i, ], Y[i], conf[i, , drop = FALSE], L), error = function(e) NULL)
  }, mc.cores = cores)
  ok <- !vapply(boot, is.null, TRUE)
  boot <- simplify2array(boot[ok])                     # [pair, tau, method, b]

  sdb <- apply(boot, 1:3, sd)
  lo <- apply(boot, 1:3, quantile, 0.005); hi <- apply(boot, 1:3, quantile, 0.995)
  z <- qnorm(0.995)
  saveRDS(list(N = N, q = q, L = L, B_ok = sum(ok), est = est, boot = boot,
               normal = list(lo = est - z * sdb, hi = est + z * sdb),
               percentile = list(lo = lo, hi = hi),
               secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
          sprintf("cov_N%d_q%03d.rds", N, q))
  cat(sprintf("N=%d q=%d L=%d ok=%d/%d %.0fs\n", N, q, L, sum(ok), B,
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
