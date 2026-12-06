# Outcome-regression CV with Tan-style q99 candidate cap and full-sample FPCA.
# Retain direct QR least squares and the original R discrete inner product.
# A single selected dimension is shared by functional QTE and ATE (Para/Np).
fpca_fixed <- function(Z, components = NULL) {
  Z <- as.matrix(Z)
  mu <- colMeans(Z)
  centered <- sweep(Z, 2L, mu, "-")
  eg <- eigen(crossprod(centered) / (nrow(Z) - 1L), symmetric = TRUE)
  rank <- sum(eg$values > max(eg$values) * 1e-10)
  if (rank < 1L) stop("Treatment has no nonzero principal components.")
  if (is.null(components)) components <- rank
  if (components < 1L || components > rank) stop("Invalid FPCA dimension.")
  efn <- eg$vectors[, seq_len(components), drop = FALSE] * sqrt(ncol(Z))
  list(mu = mu, efn = efn, scr = centered %*% efn / ncol(Z),
       L = components, rank = rank,
       eigenvalues = eg$values,
       cumulative_pve = cumsum(pmax(eg$values, 0)) / sum(pmax(eg$values, 0)),
       explained_variance = sum(pmax(eg$values[seq_len(components)], 0)) /
         sum(pmax(eg$values, 0)))
}

select_fpca_cv <- function(Z, Y, conf, folds = 10L, seed = 20250930L, min_pve = NULL) {
  Z <- as.matrix(Z); conf <- as.matrix(conf); Y <- as.numeric(Y)
  n <- length(Y)
  stopifnot(nrow(Z) == n, nrow(conf) == n, all(is.finite(Z)),
            all(is.finite(Y)), all(is.finite(conf)), folds >= 2L, folds <= n)
  # Preserve callers' RNG state; all candidate dimensions use identical folds.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
          else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
            rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  fold_id <- sample(rep(seq_len(folds), length.out = n))
  # Fit the treatment mean/eigenfunctions/scores once on the full sample,
  # as in Tan's CV_OR.m. Validation curves therefore participate in FPCA.
  basis <- fpca_fixed(Z)
  q99 <- which(basis$cumulative_pve >= 0.99)[1L]
  if (is.na(q99) || q99 > basis$rank)
    stop("The 99% variance candidate cap exceeds the numerical FPCA rank.")
  min_train <- n - max(tabulate(fold_id, nbins = folds))
  if (q99 + ncol(conf) + 1L >= min_train)
    stop("Insufficient training observations for the largest candidate dimension.")
  qmin <- 1L
  if (!is.null(min_pve)) {
    stopifnot(length(min_pve) == 1L, is.finite(min_pve), min_pve > 0, min_pve <= 0.99)
    qmin <- which(basis$cumulative_pve >= min_pve)[1L]
  }
  candidates <- seq.int(qmin, q99)
  loss <- matrix(NA_real_, length(candidates), folds)
  for (k in seq_len(folds)) {
    train <- which(fold_id != k); test <- which(fold_id == k)
    for (j in seq_along(candidates)) {
      d <- candidates[j]
      cols <- seq_len(d)
      train_x <- cbind(1, basis$scr[train, cols, drop = FALSE], conf[train, , drop = FALSE])
      test_x <- cbind(1, basis$scr[test, cols, drop = FALSE], conf[test, , drop = FALSE])
      fit <- lm.fit(train_x, Y[train])
      if (fit$rank != ncol(train_x)) stop("Rank-deficient CV outcome model.")
      loss[j, k] <- sum((Y[test] - drop(test_x %*% fit$coefficients))^2)
    }
  }
  mse <- rowSums(loss) / n
  selected <- candidates[which.min(mse)] # smallest dimension wins exact ties
  # Reuse exactly the same full-sample basis for the final effect estimation.
  basis$efn <- basis$efn[, seq_len(selected), drop = FALSE]
  basis$scr <- basis$scr[, seq_len(selected), drop = FALSE]
  basis$L <- selected
  basis$explained_variance <- basis$cumulative_pve[selected]
  list(selected = selected, explained_variance = basis$explained_variance,
       candidates = candidates, q99 = q99, min_pve = min_pve, candidate_variance_threshold = 0.99,
       fpca_scope = "full_sample", regression = "QR_least_squares",
       inner_product = "discrete_mean", version = if (is.null(min_pve)) "full_sample_q99_v1" else "full_sample_pve_range_v1",
       mse = mse, fold_sse = loss, fold_id = fold_id, folds = folds, seed = seed,
       fpca = basis)
}

# Content-addressed weight cache: exact input matrices and estimator bodies.
# Re-running after a graphics failure does not repeat expensive optimizations.
weight_cache_path <- function(method, scores, conf, N) {
  dir.create("cv_weight_cache", showWarnings = FALSE)
  input <- tempfile(tmpdir = "cv_weight_cache")
  on.exit(unlink(input))
  estimator <- if (method == "para") FCBPS else npFCBPS.Functional
  saveRDS(list(method = method, scores = scores, conf = conf, N = N,
               estimator = body(estimator), formals = formals(estimator)), input)
  file.path("cv_weight_cache", paste0(method, "_", unname(tools::md5sum(input)), ".rds"))
}
