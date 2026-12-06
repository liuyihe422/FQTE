# Patient-level percentile intervals, conditional on the selected FPC dimension.
bootstrap_effect_curves <- function(r, repetitions, seed, level=.95) {
  d <- r$data
  n <- length(d$Y)
  taus <- r$slope_taus
  methods <- c('para', 'np')
  set.seed(seed)
  draws <- array(NA_real_, c(length(d$grid), length(taus), repetitions, length(methods)))
  failures <- matrix('', repetitions, length(methods), dimnames=list(NULL, methods))
  for (b in seq_len(repetitions)) {
    idx <- sample.int(n, n, replace=TRUE)
    basis <- tryCatch(fpca_fixed(d$Z[idx,,drop=FALSE], r$fpca$L), error=identity)
    if (inherits(basis, 'error')) {
      failures[b,] <- conditionMessage(basis)
      next
    }
    y <- d$Y[idx]
    conf <- d$conf[idx,,drop=FALSE]
    for (m in seq_along(methods)) {
      curves <- tryCatch({
        fitted_weights <- estimate_weights(basis$scr, conf, methods[m], quiet=TRUE)
        if (fitted_weights$convergence != 0L) stop('Weight optimization did not converge')
        w <- fitted_weights$w
        coefficients <- vapply(taus, function(tau) {
          coef(quantreg::rq(y ~ basis$scr, tau=tau, weights=w))[-1L]
        }, numeric(basis$L))
        curves <- basis$efn %*% matrix(coefficients, nrow=basis$L)
        stopifnot(all(is.finite(curves)))
        curves
      }, error=identity)
      if (inherits(curves, 'error')) failures[b,m] <- conditionMessage(curves)
      else draws[,,b,m] <- curves
    }
    if (b %% 100L == 0L || b == repetitions)
      cat(r$dataset, 'bootstrap', b, '/', repetitions, '\n')
  }
  bounds <- setNames(vector('list', length(methods)), methods)
  diagnostics <- data.frame(method=methods, requested=repetitions,
                            valid=colSums(failures==''), level=level, seed=seed)
  if (any(diagnostics$valid < ceiling(.95*repetitions)))
    stop('Fewer than 95% successful bootstrap replicates: ',
         paste(methods, diagnostics$valid, collapse=', '), '. ',
         paste(unique(failures[nzchar(failures)]), collapse='; '))
  tail <- (1-level)/2
  for (m in seq_along(methods)) {
    sample <- draws[,,failures[,m]=='',m,drop=FALSE]
    bounds[[m]] <- list(
      lower=apply(sample,c(1,2),quantile,probs=tail,names=FALSE),
      upper=apply(sample,c(1,2),quantile,probs=1-tail,names=FALSE))
  }
  list(bounds=bounds, diagnostics=diagnostics, failures=failures)
}
