# Bias, variance and RMSE of the FQTE for Pairs 1-4 (Setting 1), from the slope
# estimates saved by revise_1.R (simu1_N<N>_<tau>_<k>_beta.rds), and coverage
# from the coverage run (cov_N<N>_q<q>.rds).
# FQTE estimate = integral of beta_hat(t) d(t), trapezoid rule on the 51-point grid.
# Usage: Rscript pairs_tables.R <out dir>

code <- Sys.getenv("SIM_CODE", ".")
grab <- function(f, names) {
  env <- new.env()
  for (e in parse(file.path(code, f)))
    if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") &&
        as.character(e[[2]])[1] %in% names) eval(e, env)
  env
}
getX <- grab("revise_1.R", "getX")$getX
pt <- readRDS(file.path(code, "pair_truth.rds"))
out <- commandArgs(trailingOnly = TRUE)[1]
tgrid <- 0:50/50
trap <- c(0.5, rep(1, length(tgrid) - 2), 0.5) / (length(tgrid) - 1)
dmat <- sapply(pt$pairs, function(p) drop(getX(matrix(p$x1 - p$x2, 1), tgrid)$X))
combo <- c("1" = "PVE*=0.95, PVE=0.95", "2" = "PVE*=0.95, PVE=0.99",
           "3" = "PVE*=0.99, PVE=0.95", "4" = "PVE*=0.99, PVE=0.99")

rows <- list()
for (f in Sys.glob(file.path(out, "revise_1_N*", "simu1_N*_beta.rds"))) {
  m <- regmatches(basename(f), regexec("simu1_N([0-9]+)_([0-9.]+)_([1-4])_beta.rds", basename(f)))[[1]]
  b <- readRDS(f)
  for (het in c(FALSE, TRUE)) for (meth in c("u", "np", "para")) {
    est <- t(b[[if (het) "het" else "homo"]][[meth]] * trap) %*% dmat   # Q x 4
    for (p in colnames(dmat)) {
      tt <- pt$truth; tr <- tt$truth[tt$pair == p & tt$het == het & abs(tt$tau - as.numeric(m[3])) < 1e-9]
      e <- est[, p]
      rows[[length(rows) + 1]] <- data.frame(N = as.integer(m[2]), tau = as.numeric(m[3]),
        combo = combo[m[4]], het = het, pair = p, method = meth, truth = tr,
        bias = mean(e) - tr, var = mean((e - mean(e))^2), rmse = sqrt(mean((e - tr)^2)))
    }
  }
}
if (length(rows)) {
  tab <- do.call(rbind, rows)
  write.csv(tab, file.path(out, "pairs_table.csv"), row.names = FALSE)
  print(subset(tab, pair == "pair1" & !het & combo == combo[1]), row.names = FALSE)
}

cf <- Sys.glob(file.path(out, "coverage", "cov_N*_q*.rds"))
if (length(cf)) {
  cov <- list()
  for (f in cf) {
    r <- readRDS(f)
    for (type in c("normal", "percentile")) {
      lo <- r[[type]]$lo; hi <- r[[type]]$hi
      for (p in dimnames(lo)[[1]]) for (j in seq_along(dimnames(lo)[[2]])) for (meth in dimnames(lo)[[3]]) {
        tau <- as.numeric(dimnames(lo)[[2]][j])
        tt <- pt$truth; tr <- tt$truth[tt$pair == p & !tt$het & abs(tt$tau - tau) < 1e-9]
        cov[[length(cov) + 1]] <- data.frame(N = r$N, q = r$q, pair = p, tau = tau, method = meth, type = type,
          cover = lo[p, j, meth] <= tr & tr <= hi[p, j, meth], length = hi[p, j, meth] - lo[p, j, meth])
      }
    }
  }
  cov <- do.call(rbind, cov)
  ct <- aggregate(cbind(cover, length) ~ N + pair + tau + method + type, data = cov, FUN = mean)
  ct$n_rep <- aggregate(cover ~ N + pair + tau + method + type, data = cov, FUN = length)$cover
  ct$cover <- 100 * ct$cover
  write.csv(ct, file.path(out, "coverage_table.csv"), row.names = FALSE)
  print(subset(ct, pair == "pair1" & method != "u"), row.names = FALSE)
}
