# Balance and weight diagnostics from the saved raw output of the main run.
# For every replicate and both weight truncations (PVE* = 0.95, 0.99):
#   - F-statistic of the (weighted) regression of each weight-model score on the
#     covariates: OLS, parametric WLS, nonparametric WLS (Figure boxplot4 / S1);
#   - effective sample size and largest weight relative to the mean;
#   - largest absolute weighted correlation between a score and a covariate;
#   - selected lambda (theta) of the nonparametric method, optim convergence code.
# Usage: Rscript balance.R <out dir>   (reads */*_raw.rds, writes balance_long.csv, weights_summary.csv)

code <- Sys.getenv("SIM_CODE", ".")
grab <- function(f, names) {
  env <- new.env()
  for (e in parse(file.path(code, f)))
    if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") &&
        as.character(e[[2]])[1] %in% names) eval(e, env)
  env
}
FPCA <- grab("revise_1.R", "FPCA")$FPCA
out <- commandArgs(trailingOnly = TRUE)[1]
files <- Sys.glob(file.path(out, "*", "*_raw.rds"))

wcor <- function(A, C, w) {
  w <- w / sum(w)
  sc <- function(M) { M <- sweep(M, 2, colSums(M * w)); sweep(M, 2, sqrt(colSums(M^2 * w)), "/") }
  max(abs(t(sc(A) * w) %*% sc(C)))
}
fstat <- function(y, C, w) unname(summary(lm(y ~ C, weights = w))$fstatistic[1])

bal <- list(); wsum <- list()
for (f in files) {
  r <- readRDS(f); tag <- sub("_raw.rds", "", basename(f))
  for (stage in 1:2) {
    pve <- c(0.95, 0.99)[stage]; res <- r[[paste0("results_", stage)]]
    for (q in seq_along(res)) {
      d <- r$simu_data[[q]]; C <- as.matrix(d$conf)
      A <- FPCA(d$X, pve = pve)$scr
      W <- list(OLS = rep(1, nrow(A)), Parametric = res[[q]]$w.para, Nonparametric = as.numeric(res[[q]]$w.np))
      for (m in names(W)) {
        w <- W[[m]]
        bal[[length(bal) + 1]] <- data.frame(tag = tag, pve_star = pve, q = q, method = m,
                                             score = seq_len(ncol(A)),
                                             F = sapply(seq_len(ncol(A)), function(k) fstat(A[, k], C, w)))
        wsum[[length(wsum) + 1]] <- data.frame(tag = tag, pve_star = pve, q = q, method = m, L = ncol(A),
                                               ess = sum(w)^2 / sum(w^2), maxw = max(w) / mean(w),
                                               max_wcor = wcor(A, C, w),
                                               theta = if (m == "Nonparametric") res[[q]]$w.theta else NA,
                                               conv = if (m == "Parametric") res[[q]]$w.conv else NA)
      }
    }
  }
  cat(tag, "done\n")
}
write.csv(do.call(rbind, bal), file.path(out, "balance_long.csv"), row.names = FALSE)
ws <- do.call(rbind, wsum)
write.csv(ws, file.path(out, "weights_summary.csv"), row.names = FALSE)
print(aggregate(cbind(ess, maxw, max_wcor, theta) ~ tag + pve_star + method, data = ws,
                FUN = median, na.action = na.pass))
