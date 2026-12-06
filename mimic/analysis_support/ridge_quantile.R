# Exact weighted check loss + ridge, with unpenalized intercept.
# Minimize sum(w/sum(w)*rho_tau(y_std-a-X_std b)) + lambda/2*sum(b^2).
# CV is conditional on full-sample balancing weights; only lambda is tuned.
ridge_setup <- function(X,y,w,tau,lambda,accuracy=1e-6) {
  list(X=X,y=y,w=w,tau=tau,n=length(y),p=ncol(X))
}
ridge_solve <- function(problem,lambda,dense=FALSE) {
  X <- problem$X; y <- problem$y; tau <- problem$tau; n <- problem$n
  v <- n*problem$w/sum(problem$w)
  # Exact convex dual: min alpha'XX'alpha/(2*n*lambda)-y'alpha,
  # sum(alpha)=0, v*(tau-1)<=alpha<=v*tau. H is passed as its low-rank
  # factor, retaining ALL columns of X. No kernel approximation is used.
  fit <- tryCatch(
    kernlab::ipop(c=-y,H=if(dense) tcrossprod(X)/(n*lambda) else X/sqrt(n*lambda),A=matrix(1,1,n),b=0,
      l=v*(tau-1),u=v*tau,r=0,sigf=9,maxiter=150),
    error=function(e) {
      # Same quadratic objective in observation space; avoid unstable
      # low-rank-factor Cholesky updates for ill-conditioned weighted fits.
      kernlab::ipop(c=-y,H=tcrossprod(X)/(n*lambda),A=matrix(1,1,n),b=0,
        l=v*(tau-1),u=v*tau,r=0,sigf=9,maxiter=150)
    })
  alpha <- drop(kernlab::primal(fit)); b <- drop(crossprod(X,alpha))/(n*lambda)
  residual <- y-drop(X%*%b)
  ord <- order(residual)
  a <- residual[ord][which(cumsum(v[ord])>=tau*sum(v))[1L]]
  primal <- sum(v*pinball(y-a-drop(X%*%b),tau))+n*lambda/2*sum(b^2)
  dual <- sum(y*alpha)-n*lambda/2*sum(b^2)
  gap <- primal-dual
  feasibility <- max(abs(sum(alpha)),0,v*(tau-1)-alpha,alpha-v*tau)
  if(!all(is.finite(c(a,b,gap))) || feasibility>1e-6 ||
     abs(gap)>1e-6*(1+abs(primal))) {
    if(!dense) return(ridge_solve(problem,lambda,dense=TRUE))
    stop('Ridge dual failed certificate: ',kernlab::how(fit),
       '; gap=',gap,'; feasibility=',feasibility,'; lambda=',lambda)
  }
  list(coef=c(a,b),info=list(status='solved',iter=NA_integer_,
       prim_res=feasibility,dual_res=abs(gap)/(1+abs(primal)),duality_gap=gap,
       solver='kernlab::ipop exact low-rank dual',how=kernlab::how(fit)))
}
standardize_train <- function(X,y) {
  sx <- apply(X,2,sd); sx[sx<1e-12] <- 1
  sy <- sd(y); if(sy<1e-12)sy <- 1
  list(mx=colMeans(X),sx=sx,my=mean(y),sy=sy)
}
apply_scale <- function(X,s) sweep(sweep(X,2,s$mx,'-'),2,s$sx,'/')
pinball <- function(r,tau) r*(tau-(r<0))
vector_ridge_cv <- function(X,y,w,taus=c(.25,.5,.75),seed=20261001L) {
  set.seed(seed); folds <- sample(rep(1:5,length.out=length(y)))
  # Dimensionless lambda after standardizing X and y. Expand if optimum is at
  # either boundary; all candidate losses and boundary selections are saved.
  grid <- 10^seq(-4,2,by=1)
  solve_grid <- function(tau,ls) {
    losses <- matrix(NA_real_,length(ls),5)
    for(k in 1:5) {
      tr <- folds!=k; va <- !tr; s <- standardize_train(X[tr,,drop=FALSE],y[tr])
      xx <- apply_scale(X[tr,,drop=FALSE],s); yy <- (y[tr]-s$my)/s$sy
      test <- cbind(1,apply_scale(X[va,,drop=FALSE],s))
      pr <- ridge_setup(xx,yy,w[tr],tau,max(ls),accuracy=2e-6)
      for(j in order(ls,decreasing=TRUE)) {
        fit <- ridge_solve(pr,ls[j]); pred <- drop(test%*%fit$coef)*s$sy+s$my
        losses[j,k] <- sum(w[va]*pinball(y[va]-pred,tau))
      }
    }
    rowSums(losses)/sum(w)
  }
  fits <- vector('list',length(taus)); cvs <- vector('list',length(taus))
  s <- standardize_train(X,y)
  for(j in seq_along(taus)) {
    tau <- taus[j]; ls <- grid; loss <- solve_grid(tau,ls)
    for(extension in 1:3) {
      best <- which.min(loss)
      if(best!=1L && best!=length(ls)) break
      more <- if(best==1L) min(ls)/10 else max(ls)*10
      loss <- c(loss,solve_grid(tau,more)); ls <- c(ls,more)
      ord <- order(ls); ls <- ls[ord]; loss <- loss[ord]
    }
    best <- which.min(loss); lambda <- ls[best]
    pr <- ridge_setup(apply_scale(X,s),(y-s$my)/s$sy,w,tau,lambda,accuracy=1e-7)
    fit <- ridge_solve(pr,lambda)
    beta <- fit$coef[-1]*s$sy/s$sx
    intercept <- s$my+s$sy*fit$coef[1]-sum(s$mx*beta)
    fits[[j]] <- list(beta=beta,intercept=intercept,lambda=lambda,info=fit$info,
                      boundary=best%in%c(1,length(ls)))
    cvs[[j]] <- data.frame(tau=tau,lambda=ls,weighted_check_loss=loss,selected=seq_along(ls)==best)
    cat('Vector ridge tau',tau,'lambda',lambda,'CV loss',loss[best],'boundary',fits[[j]]$boundary,'\n')
  }
  list(beta=do.call(cbind,lapply(fits,`[[`,'beta')),
       curve_beta=ncol(X)*do.call(cbind,lapply(fits,`[[`,'beta')),
       fits=fits,cv=do.call(rbind,cvs),fold_id=folds,seed=seed,taus=taus,
       objective='weighted mean check loss on standardized Y/X + lambda/2 * ||b||^2; intercept unpenalized',
       scale=s,weight_scope='full-sample balancing weights fixed in lambda CV')
}
