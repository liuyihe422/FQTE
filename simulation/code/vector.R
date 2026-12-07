# Vector-based comparison (rerun v2), adapted from Yihe's simu_vector_all.R.
#
# The treatment is the trajectory's values at the 51 grid points, used as a 51-dimensional vector
# without FPCA truncation. Outcome model: ridge-penalized weighted quantile regression
#   sum_i w_i rho_tau(Y_i - alpha - X_i' gamma) + lambda/2 ||gamma||^2, sum(w) = 1, intercept unpenalized,
# lambda chosen by 5-fold CV over 10^(-4:2). The slope estimate on the beta(t) scale is 51 * gamma.
# Weights: parametric CBFPS on all nonzero singular directions of X (whitened, rank 6);
# nonparametric CBFPS on a non-redundant subset of the 51 columns, rho rescaled to keep the
# full-column penalty (Yihe's vector_np_weights). The ridge solver and weight code are Yihe's, unchanged.
#
# Changes from Yihe's script (rerun):
#  - data come from the generators in revise_1/23/45/6.R, called in the same order with the same seed,
#    so each replicate uses exactly the dataset of the functional run (incl. v2: W2, W3 variance 0.5,
#    Setting 6 all scores bimodal);
#  - npFCBPS.R is the rerun version (fixed sign, lambda in [0,1]); rho = NP_C/N in every setting
#    (Yihe: 1/N, and 0.5 in Setting 6);
#  - one replicate per call, saved to its own file (restartable); tables are built by vector_tables.R.
#
# Usage: Rscript -e 'source("vector.R")' <group: 1|23|45|6> <N> <q_from> <q_to>   (writes to cwd)

suppressMessages({library(mvtnorm); library(kernlab)})
code <- Sys.getenv("SIM_CODE", ".")
source(file.path(code, "FCBPS.R")); source(file.path(code, "npFCBPS.R"))
grab <- function(f, names) {
  env <- new.env()
  for (e in parse(file.path(code, f)))
    if (is.call(e) && as.character(e[[1]]) %in% c("=", "<-") &&
        as.character(e[[2]])[1] %in% names) eval(e, env)
  env
}
args <- commandArgs(trailingOnly = TRUE)
group <- args[1]; N <- as.integer(args[2]); q_from <- as.integer(args[3]); q_to <- as.integer(args[4])
NP_C <- as.numeric(Sys.getenv("NP_C", "0.01"))
VEC_NP <- Sys.getenv("VEC_NP", "cols")
gen <- grab(switch(group, "1" = "revise_1.R", "23" = "revise_23.R", "45" = "revise_45.R", "6" = "revise_6.R"),
            c("getFPC", "getC_ln", "getX", "getY_quantile", "getY_quantile_Hetero", "getY2_quantile",
              "getY2_quantile_Hetero", "r_bimodal", "getC_bimodal", "getFPC_bimodal"))
for (f in ls(gen)) environment(gen[[f]]) <- gen

P <- 6; taus <- c(0.25, 0.5, 0.75); tgrid <- 0:50/50
ridge_folds <- 5; ridge_lambdas <- 10^seq(-4, 2, length.out = 7)

# ---- Yihe's ridge quantile regression and vector weights (unchanged) ----
check_loss = function(r, tau) r * (tau - (r < 0))
ridge_design = function(X){
  sx = svd(X,nv=0)
  keep = sx$d > max(dim(X))*max(sx$d)*.Machine$double.eps
  list(u=sx$u[,keep,drop=FALSE],d=sx$d[keep])
}
ridge_cv_design = function(X,fold_id){
  list(full=ridge_design(X),folds=lapply(seq_len(max(fold_id)),function(k)
    ridge_design(X[fold_id!=k,,drop=FALSE])))
}
ridge_fit = function(X, Y, tau, weights = NULL, lambda, design = NULL){
  X = as.matrix(X); n = nrow(X)
  if (is.null(weights)) weights = rep(1/n,n)
  if (any(!is.finite(weights)) || any(weights<=0)) stop("Invalid regression weights")
  weights = as.numeric(weights/sum(weights))
  if (is.null(design)) design = ridge_design(X)
  H = sweep(design$u,2,design$d/sqrt(lambda),"*")
  if (ncol(H)==n) H = tcrossprod(H)
  opt = kernlab::ipop(c=-Y,H=H,A=matrix(1,1,n),b=0,
                     l=-(1-tau)*weights,u=tau*weights,r=0,
                     sigf=9,maxiter=150)
  if (kernlab::how(opt) != "converged") stop("Ridge QP failed: ",kernlab::how(opt))
  a = as.numeric(kernlab::primal(opt))
  slopes = as.numeric(crossprod(X,a))/lambda
  residual = Y-as.numeric(X %*% slopes)
  ord = order(residual)
  intercept = residual[ord][which(cumsum(weights[ord])>=tau)[1]]
  primal = sum(weights*check_loss(residual-intercept,tau))+lambda/2*sum(slopes^2)
  dual = sum(Y*a)-lambda/2*sum(slopes^2)
  gap = primal-dual
  feasible = abs(sum(a))<1e-7 && all(a>=-(1-tau)*weights-1e-7) && all(a<=tau*weights+1e-7)
  if (!feasible || !is.finite(gap) || abs(gap)>1e-5*(1+abs(primal)))
    stop(sprintf("Ridge QP accuracy failed: tau=%g lambda=%g gap=%g",tau,lambda,gap))
  list(coefficients=c(intercept,slopes),lambda=lambda,duality_gap=gap)
}
ridge_cv = function(X, Y, tau, weights = NULL, fold_id, lambdas = ridge_lambdas, design = NULL){
  n = nrow(X)
  if (is.null(weights)) weights = rep(1/n,n)
  weights = as.numeric(weights/sum(weights))
  if (is.null(design)) design = ridge_cv_design(X,fold_id)
  losses = matrix(0, max(fold_id), length(lambdas))
  for (k in seq_len(max(fold_id))) {
    val = fold_id == k; tr = !val
    for (j in seq_along(lambdas)) {
      fit = ridge_fit(X[tr,,drop=FALSE],Y[tr],tau,weights[tr],lambdas[j],design=design$folds[[k]])
      residual = Y[val]-as.numeric(cbind(1,X[val,,drop=FALSE]) %*% fit$coefficients)
      losses[k,j] = sum(weights[val]*check_loss(residual,tau))
    }
  }
  scores = colSums(losses)
  j = which.min(scores)
  fit = ridge_fit(X,Y,tau,weights,lambdas[j],design=design$full)
  fit$cv_loss = scores[j]
  fit$lambda_boundary = j %in% c(1,length(lambdas))
  fit
}
weight_coordinates = function(X){
  Xc = scale(X,center=TRUE,scale=FALSE)
  ss = svd(Xc, nv=0)
  keep = ss$d > max(dim(Xc))*max(ss$d)*.Machine$double.eps
  ss$u[,keep,drop=FALSE]*sqrt(nrow(X)-1)
}
vector_np_weights = function(X, conf, rho){
  xs = scale(X)
  qr_x = qr(xs)
  ids = qr_x$pivot[seq_len(qr_x$rank)]
  cs = scale(conf %*% solve(chol(var(conf))))
  cor_full = cor(cbind(xs,cs))[seq_len(ncol(xs)),ncol(xs)+seq_len(ncol(cs)),drop=FALSE]
  full_norm = sum(cor_full^2)
  selected_norm = sum(cor_full[ids,,drop=FALSE]^2)
  rho_equiv = if (full_norm>0) rho*selected_norm/full_norm else rho
  npFCBPS.Functional(X[,ids,drop=FALSE],conf,rho=rho_equiv)
}

# ---- one replicate: same data as revise_<group>.R single_simulation ----
one_rep <- function(q) {
  set.seed(2025 + q)
  if (group == "6") {
    conf <- gen$getC_bimodal(N)$C; FPC <- gen$getFPC_bimodal(N, conf)$A
  } else {
    C <- rmvnorm(N, mean = rep(0, P), sigma = diag(P)); FPC <- gen$getFPC(C)$A; conf <- gen$getC_ln(C)$C
  }
  X <- gen$getX(FPC, tgrid = tgrid)$X
  Ys <- list(Y = gen$getY_quantile(FPC, conf, taus = taus)$Y,
             Y_Hetero = gen$getY_quantile_Hetero(FPC, conf, taus = taus)$Y)
  if (group %in% c("23", "45")) {
    Ys$Y2 <- gen$getY2_quantile(FPC, conf, taus = taus)$Y
    Ys$Y2_Hetero <- gen$getY2_quantile_Hetero(FPC, conf, taus = taus)$Y
  }
  t0 <- Sys.time()
  w_para <- FCBPS(weight_coordinates(X), conf)$weights
  # VEC_NP=cols (default): Yihe's vector_np_weights, which balances the first rank(X) grid columns kept by qr();
  # VEC_NP=svd: balance the nonzero singular directions of X, the coordinates the parametric weights use.
  np <- if (VEC_NP == "svd") npFCBPS.Functional(weight_coordinates(X), conf, rho = NP_C / N) else
    vector_np_weights(X, conf, rho = NP_C / N)
  w_np <- as.numeric(np$w)
  stopifnot(all(is.finite(w_para)), all(w_para > 0), all(is.finite(w_np)), all(w_np > 0))
  fold_id <- sample(rep(seq_len(ridge_folds), length.out = N))
  design <- ridge_cv_design(X, fold_id)
  W <- list(u = NULL, np = w_np, para = w_para)
  slopes <- list(); diag <- list()
  for (y in names(Ys)) for (tau in taus) for (m in names(W)) {
    fit <- ridge_cv(X, Ys[[y]], tau, W[[m]], fold_id = fold_id, design = design)
    key <- paste(y, tau, m, sep = "|")
    slopes[[key]] <- ncol(X) * fit$coefficients[-1]
    diag[[key]] <- data.frame(y = y, tau = tau, method = m, lambda = fit$lambda,
                              boundary = fit$lambda_boundary, gap = fit$duality_gap)
  }
  ess <- function(w) 1 / sum((w / sum(w))^2)
  list(q = q, group = group, N = N, np_c = NP_C, vec_np = VEC_NP, slopes = slopes, diag = do.call(rbind, diag),
       theta_np = np$theta, ess = c(np = ess(w_np), para = ess(w_para)),
       secs = as.numeric(difftime(Sys.time(), t0, units = "secs")),
       host = Sys.info()[["nodename"]], r = R.version.string, blas = extSoftVersion()[["BLAS"]])
}

for (q in q_from:q_to) {
  f <- sprintf("vec%s_N%d_q%03d.rds", group, N, q)
  if (file.exists(f)) next
  r <- tryCatch(one_rep(q), error = function(e) e)
  if (inherits(r, "error")) {
    cat(sprintf("FAILED group=%s N=%d q=%d: %s\n", group, N, q, conditionMessage(r)))
    next
  }
  saveRDS(r, f)
  cat(sprintf("done group=%s N=%d q=%d (%.0f s)\n", group, N, q, r$secs))
}
