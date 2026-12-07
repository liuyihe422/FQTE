# Tables for the vector-based comparison, from the per-replicate files written by vector.R.
# Slope: MedSE (median over replicates of the grid-averaged squared error), MSE (mean of it) and
# SB (grid-averaged squared bias of the mean estimate), against the same truths as the functional
# run (homoscedastic: beta(t); heteroscedastic: Monte Carlo pseudo-true slope, het_truth.rds).
# Pairs (Setting 1): bias, variance, RMSE of the FQTE, with the pairs and truths of pair_truth.rds
# and the trapezoid rule of pairs_tables.R.
# Usage: Rscript -e 'source("vector_tables.R")' <dir with vec*.rds>   (writes vector_slope.csv, vector_pairs.csv)

code <- Sys.getenv("SIM_CODE", ".")
grab <- function(f, names) {
  env <- new.env()
  for (e in parse(file.path(code, f)))
    if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") &&
        as.character(e[[2]])[1] %in% names) eval(e, env)
  env
}
getX <- grab("revise_1.R", "getX")$getX
het_truth <- readRDS(file.path(code, "het_truth.rds"))
pt <- readRDS(file.path(code, "pair_truth.rds"))
dir <- commandArgs(trailingOnly = TRUE)[1]
tgrid <- 0:50/50
beta <- 2*sqrt(2)*sin(2*pi*tgrid) + sqrt(2)*cos(2*pi*tgrid) +
  0.5*sqrt(2)*sin(4*pi*tgrid) + 0.5*sqrt(2)*cos(4*pi*tgrid)
trap <- c(0.5, rep(1, length(tgrid) - 2), 0.5) / (length(tgrid) - 1)
dmat <- sapply(pt$pairs, function(p) drop(getX(matrix(p$x1 - p$x2, 1), tgrid)$X))
setting_of <- function(group, y) switch(group, "1" = "simu1", "6" = "simu6",
  "23" = if (grepl("^Y2", y)) "simu3" else "simu2", "45" = if (grepl("^Y2", y)) "simu5" else "simu4")

fs <- Sys.glob(file.path(dir, "vec*_N*_q*.rds"))
R <- lapply(fs, readRDS)
key <- vapply(R, function(r) paste(r$group, r$N), "")
slope_rows <- list(); pair_rows <- list(); diag_rows <- list()
for (k in unique(key)) {
  rr <- R[key == k]; group <- rr[[1]]$group; N <- rr[[1]]$N
  diag_rows[[k]] <- data.frame(group = group, N = N, reps = length(rr),
    ess_np = median(sapply(rr, function(r) r$ess[["np"]])),
    ess_para = median(sapply(rr, function(r) r$ess[["para"]])),
    theta_np = median(sapply(rr, function(r) r$theta_np)),
    boundary_share = mean(unlist(lapply(rr, function(r) r$diag$boundary))),
    secs_median = median(sapply(rr, function(r) r$secs)))
  for (sk in names(rr[[1]]$slopes)) {
    p <- strsplit(sk, "|", fixed = TRUE)[[1]]; y <- p[1]; tau <- as.numeric(p[2]); m <- p[3]
    het <- grepl("Hetero", y); s <- setting_of(group, y)
    truth <- if (het) het_truth[[s]][[as.character(tau)]] else beta
    M <- sapply(rr, function(r) r$slopes[[sk]])                         # 51 x Q
    se <- colMeans((M - truth)^2)
    slope_rows[[length(slope_rows) + 1]] <- data.frame(setting = s, N = N, tau = tau, het = het,
      method = m, Q = ncol(M), MedSE = median(se), MSE = mean(se), SB = mean((rowMeans(M) - truth)^2))
    if (s == "simu1") {
      est <- t(M * trap) %*% dmat                                       # Q x pairs
      for (pr in colnames(dmat)) {
        tt <- pt$truth; tr <- tt$truth[tt$pair == pr & tt$het == het & abs(tt$tau - tau) < 1e-9]
        e <- est[, pr]
        pair_rows[[length(pair_rows) + 1]] <- data.frame(N = N, tau = tau, het = het, pair = pr,
          method = m, truth = tr, bias = mean(e) - tr, var = mean((e - mean(e))^2), rmse = sqrt(mean((e - tr)^2)))
      }
    }
  }
}
slope <- do.call(rbind, slope_rows); pairs <- do.call(rbind, pair_rows)
write.csv(slope, file.path(dir, "vector_slope.csv"), row.names = FALSE)
write.csv(pairs, file.path(dir, "vector_pairs.csv"), row.names = FALSE)
write.csv(do.call(rbind, diag_rows), file.path(dir, "vector_diag.csv"), row.names = FALSE)
print(do.call(rbind, diag_rows), row.names = FALSE, digits = 3)
print(subset(slope, setting == "simu1" & N == 400 & !het), row.names = FALSE, digits = 4)
