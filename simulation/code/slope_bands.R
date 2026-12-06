# Pointwise bootstrap percentile bands for the slope function (one dataset, Setting 1,
# homoscedastic, PVE = PVE* = 0.95), parametric and nonparametric weights.
# Replaces Figure fig:bootstrap (N = 800) and Supplement Figure fig:bootstrap400 (N = 400).
# Usage: Rscript slope_bands.R N [q] [B] [level]   (writes <tau>bootstrap<N>.png to the cwd)
suppressMessages({library(mvtnorm); library(quantreg); library(parallel)})
code <- Sys.getenv("SIM_CODE", ".")
source(file.path(code, "FCBPS.R")); source(file.path(code, "npFCBPS.R"))
grab <- function(f, names) { env <- new.env(); for (e in parse(file.path(code, f)))
  if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") && as.character(e[[2]])[1] %in% names) eval(e, env); env }
e1 <- grab("revise_1.R", c("getFPC", "getC_ln", "getX", "getY_quantile", "FPCA"))
a <- commandArgs(TRUE); N <- as.integer(a[1]); q <- if (length(a) > 1) as.integer(a[2]) else 1
B <- if (length(a) > 2) as.integer(a[3]) else 1000; lev <- if (length(a) > 3) as.numeric(a[4]) else 0.95
c_np <- as.numeric(Sys.getenv("NP_C", "0.01")); cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", 1))
tgrid <- 0:50/50; taus <- c(0.25, 0.5, 0.75)
set.seed(2025 + q)
C <- rmvnorm(N, rep(0, 6), diag(6)); FPC <- e1$getFPC(C)$A; conf <- e1$getC_ln(C)$C
X <- e1$getX(FPC, tgrid)$X; Y <- e1$getY_quantile(FPC, conf, taus = taus)$Y
L <- e1$FPCA(X, 0.95)$L
fpca_L <- function(X, L) { dX <- sweep(X, 2, colMeans(X)); ev <- eigen(cov(dX), symmetric = TRUE)
  efn <- ev$vectors[, 1:L, drop = FALSE] * sqrt(ncol(X)); list(scr = dX %*% efn / ncol(X), efn = efn) }
slopes <- function(X, Y, conf) {   # array [t, tau, method]
  f <- fpca_L(X, L)
  w <- list(para = FCBPS(f$scr, conf)$weights, np = npFCBPS.Functional(f$scr, conf, rho = c_np / nrow(X))$w)
  out <- array(NA, c(length(tgrid), 3, 2), dimnames = list(NULL, taus, names(w)))
  for (m in names(w)) for (j in 1:3) out[, j, m] <- f$efn %*% coef(rq(Y ~ f$scr, tau = taus[j], weights = w[[m]]))[-1]
  out
}
set.seed(200000 + q); idx <- replicate(B, sample.int(N, N, replace = TRUE))
bt <- mclapply(seq_len(B), function(b) { i <- idx[, b]
  tryCatch(slopes(X[i, ], Y[i], conf[i, , drop = FALSE]), error = function(e) NULL) }, mc.cores = cores)
bt <- simplify2array(bt[!vapply(bt, is.null, TRUE)])
beta <- drop(e1$getX(matrix(c(2, 1, 0.5, 0.5, 0, 0), 1), tgrid)$X)
saveRDS(list(N = N, q = q, L = L, level = lev, tgrid = tgrid, taus = taus, beta = beta, boot = bt), sprintf("bands_N%d.rds", N))
if (nzchar(Sys.getenv("NO_PLOT"))) quit(save = "no")
al <- (1 - lev) / 2
for (j in 1:3) {
  png(sprintf("%sbootstrap%d.png", c("0.25", "0.5", "0.75")[j], N), width = 3000, height = 1800, res = 300)
  par(mar = c(4.5, 4.5, 1, 1))
  bp <- apply(bt[, j, "para", ], 1, quantile, c(al, 1 - al)); bn <- apply(bt[, j, "np", ], 1, quantile, c(al, 1 - al))
  plot(tgrid, beta, type = "l", lwd = 2, ylim = range(bp, bn, beta), xlab = "t", ylab = expression(beta[tau](t)))
  matlines(tgrid, t(bp), lty = 2, lwd = 2, col = 1); matlines(tgrid, t(bn), lty = 3, lwd = 2, col = 1)
  legend("topright", c("True", "Para", "Np"), lty = 1:3, lwd = 2, bty = "n")
  dev.off()
  cat(sprintf("N=%d tau=%.2f: true slope inside Para band at %d/51 points, Np band at %d/51\n", N, taus[j],
              sum(beta >= bp[1, ] & beta <= bp[2, ]), sum(beta >= bn[1, ] & beta <= bn[2, ])))
}
cat("bootstrap samples used:", dim(bt)[4], " L =", L, "\n")
