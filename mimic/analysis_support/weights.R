# Same parametric and empirical-likelihood balance objectives as FCBPS.R /
# npFCBPS.R. Analytic derivatives avoid finite differences over thousands of
# full-vector parameters. No PCA or ridge penalty is used in vector weights.
para_problem <- function(treat, conf) {
  T <- scale(as.matrix(treat)); C <- scale(as.matrix(conf) %*% solve(chol(var(conf))))
  n <- nrow(T); p <- ncol(T); q <- ncol(C)
  B <- qr.solve(C,T); R <- T-C%*%B; S <- crossprod(R)/n
  upper <- upper.tri(S,diag=TRUE); off <- upper & row(S)!=col(S)
  start <- c(B,S[upper]); lo <- log(1e-6); hi <- log(1-1e-6)
  stabilizer <- pmax(lo,pmin(hi,mvtnorm::dmvnorm(T,log=TRUE)))
  last <- NULL; answer <- NULL
  eval <- function(par) {
    if(identical(par,last)) return(answer)
    B <- matrix(par[seq_len(q*p)],q,p)
    S <- matrix(0,p,p); S[upper] <- par[-seq_len(q*p)]
    S <- S+t(S)-diag(diag(S),p)
    R <- T-C%*%B; D <- crossprod(R)/n-S
    ch <- tryCatch(chol(S),error=function(e)NULL)
    raw <- rep(-Inf,n); V <- NULL
    if(!is.null(ch)) {
      inv <- chol2inv(ch); V <- R%*%inv
      raw <- -.5*(p*log(2*pi)+2*sum(log(diag(ch)))+rowSums(R*V))
    }
    w <- exp(stabilizer-pmax(lo,pmin(hi,raw)))
    G <- crossprod(T,C*w)/n
    gB <- -4*crossprod(C,R%*%D)/n; gS <- -2*D
    if(!is.null(ch)) {
      a <- w*(2/n*rowSums((T%*%G)*C))*(raw>lo & raw<hi)
      gB <- gB-crossprod(C,V*a)
      gS <- gS+.5*(sum(a)*inv-crossprod(V,V*a))
    }
    gS[off] <- 2*gS[off]
    last <<- par
    answer <<- list(value=sum(D^2)+sum(G^2),gradient=c(gB,gS[upper]),
                    weights=w/sum(w),clipped=mean(raw<=lo|raw>=hi),spd=!is.null(ch))
    answer
  }
  list(start=start,eval=eval,p=p)
}
estimate_para <- function(treat,conf) {
  prob <- para_problem(treat,conf)
  method <- if(prob$p>20) 'L-BFGS-B' else 'BFGS'
  control <- if(method=='L-BFGS-B') list(maxit=3000,factr=1e7,pgtol=1e-7) else list(maxit=1000,reltol=1e-10)
  fit <- optim(prob$start,function(x)prob$eval(x)$value,
               function(x)prob$eval(x)$gradient,method=method,control=control)
  a <- prob$eval(fit$par)
  list(w=a$weights,value=fit$value,convergence=fit$convergence,
       optimizer=method,counts=fit$counts,clipped_fraction=a$clipped,spd=a$spd,
       gradient_max=max(abs(a$gradient)))
}
estimate_np <- function(treat,conf,rho=.1/nrow(treat)) {
  T <- scale(as.matrix(treat)); C <- scale(as.matrix(conf)%*%solve(chol(var(conf))))
  n <- nrow(T); p <- ncol(T); q <- ncol(C)
  S <- crossprod(T,C)/(n-1)
  H0 <- cbind(T,C,do.call(cbind,lapply(seq_len(q),function(j)T*C[,j])))
  shift <- c(rep(0,p+q),as.vector(S)); K <- ncol(H0); eps <- 1/n
  # When the full set of balance equations uniquely determines (w, theta),
  # solve that feasible singleton exactly. With centered/scaled sample moments,
  # it is w=1/n and theta=(n-1)/n. A dual optimizer has no finite solution at
  # infeasible theta values; do not replace its failure with arbitrary weights.
  if(K+1L >= n+1L) {
    constraints <- cbind(rbind(1,t(H0)),c(0,-shift))
    if(qr(constraints,tol=1e-9)$rank==n+1L) {
      theta <- (n-1)/n; w <- rep(1/n,n)
      residual <- max(abs(drop(constraints%*%c(w,theta))-c(1,rep(0,K))))
      stopifnot(residual<1e-8)
      return(list(w=w,theta=theta,sumw=1,logel=n*log(n),
        value=n*log(n)-theta^2*sum(S^2)/(2*rho),convergence=0L,
        gradient_max=0,counts=c(evaluations=0L),
        optimizer='unique feasible empirical-likelihood solution (full-rank balance constraints)',
        constraint_rank=n+1L,balance_residual=residual,unique_uniform=TRUE))
    }
  }
  # Use gamma/n as optimization variable; this is only a coordinate change.
  inner <- function(theta) {
    H <- sweep(H0,2,theta*shift,'-'); last <- NULL; ans <- NULL
    eval <- function(g) {
      if(identical(g,last)) return(ans)
      arg <- n*(1-drop(H%*%g)); idx <- arg<eps
      val <- numeric(n); der <- numeric(n)
      val[!idx] <- log(arg[!idx]); der[!idx] <- 1/arg[!idx]
      val[idx] <- log(eps)-1.5+2*arg[idx]/eps-.5*(arg[idx]/eps)^2
      der[idx] <- 2/eps-arg[idx]/eps^2
      last <<- g; ans <<- list(value=-sum(val)/n,gradient=drop(crossprod(H,der)),arg=arg)
      ans
    }
    fit <- optim(rep(0,K),function(g)eval(g)$value,function(g)eval(g)$gradient,
                 method='BFGS',control=list(maxit=1500,reltol=1e-12))
    arg <- eval(fit$par)$arg
    if(any(arg<=0)) return(list(logel=-1e100,w=rep(NA_real_,n),convergence=fit$convergence))
    w <- 1/arg; sw <- sum(w); w <- w/sw
    el <- -sum(log(w)); if(abs(1-sw)>=.001) el <- el-1e4*(1+abs(1-sw))
    list(logel=el,w=w,sumw=sw,convergence=fit$convergence,
         gradient_max=max(abs(eval(fit$par)$gradient)),counts=fit$counts)
  }
  objective <- function(theta) inner(theta)$logel-theta^2*sum(S^2)/(2*rho)
  opt <- optimize(objective,c(-1,1),maximum=TRUE)
  a <- inner(opt$maximum); a$theta <- opt$maximum; a$value <- opt$objective
  a$optimizer <- 'BFGS analytic, rescaled dual coordinates'; a
}
estimate_weights <- function(T,C,method,quiet=FALSE) {
  t0 <- proc.time()[3]
  a <- if(method=='para') estimate_para(T,C) else estimate_np(T,C)
  if(any(!is.finite(a$w))||any(a$w<=0)) stop('Invalid ',method,' weights')
  a$time_seconds <- unname(proc.time()[3]-t0)
  a$ess <- 1/sum(a$w^2); a$dimension <- ncol(T)
  if(!quiet) cat(method,'dimension',ncol(T),'ESS',a$ess,'convergence',a$convergence,'seconds',a$time_seconds,'\n')
  if(a$convergence!=0) warning(method,' weight optimization did not converge')
  a
}
