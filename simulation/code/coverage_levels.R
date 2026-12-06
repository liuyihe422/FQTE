# Coverage at several nominal levels from the saved bootstrap draws (no rerun needed).
# Usage: Rscript coverage_levels.R <out dir>
code <- Sys.getenv("SIM_CODE", "."); out <- commandArgs(TRUE)[1]
pt <- readRDS(file.path(code, "pair_truth.rds"))$truth
rows <- list()
for (f in Sys.glob(file.path(out, "coverage", "cov_N*_q*.rds"))) {
  r <- readRDS(f); sdb <- apply(r$boot, 1:3, sd)
  for (lev in c(0.90, 0.95, 0.99)) {
    a <- (1 - lev) / 2
    lo_n <- r$est - qnorm(1 - a) * sdb; hi_n <- r$est + qnorm(1 - a) * sdb
    lo_p <- apply(r$boot, 1:3, quantile, a); hi_p <- apply(r$boot, 1:3, quantile, 1 - a)
    for (p in dimnames(r$est)[[1]]) for (j in 1:3) for (m in c("para", "np")) {
      tau <- as.numeric(dimnames(r$est)[[2]][j]); tr <- pt$truth[pt$pair == p & !pt$het & abs(pt$tau - tau) < 1e-9]
      rows[[length(rows) + 1]] <- data.frame(N = r$N, level = lev, pair = p, tau = tau, method = m,
        normal = lo_n[p, j, m] <= tr & tr <= hi_n[p, j, m], percentile = lo_p[p, j, m] <= tr & tr <= hi_p[p, j, m],
        len_normal = hi_n[p, j, m] - lo_n[p, j, m], len_percentile = hi_p[p, j, m] - lo_p[p, j, m])
    }
  }
}
d <- do.call(rbind, rows)
ct <- aggregate(cbind(normal, percentile) ~ N + level + pair + tau + method, d, function(x) 100 * mean(x))
ct <- merge(ct, aggregate(cbind(len_normal, len_percentile) ~ N + level + pair + tau + method, d, mean))
write.csv(ct, file.path(out, "coverage_levels.csv"), row.names = FALSE)
ct$grp <- ifelse(ct$pair %in% c("pair1", "pair2"), "Pairs 1-2", ct$pair)
s <- aggregate(cbind(normal, percentile) ~ level + method + grp + N, ct, function(x) sprintf("%.1f-%.1f", min(x), max(x)))
print(s[order(s$method, s$grp, s$N, s$level), ], row.names = FALSE)
