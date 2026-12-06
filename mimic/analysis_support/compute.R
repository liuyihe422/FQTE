run_compute <- function(dataset,root,cv_seed=NULL,shared_weights=FALSE,fixed_components=NULL,
                        outcome_jitter=0, jitter_seed=20261108L, display_taus=NULL, cv_min_pve=NULL, plot_format="png",
                        bootstrap_reps=0L, bootstrap_seed=20261201L, common_slope_axis=FALSE, bootstrap_level=.95) {
  source(file.path(root,'analysis_support/data.R'))
  source(file.path(root,'analysis_support/weights.R'))
  source(file.path(root,'analysis_support/ridge_quantile.R'))
  d <- load_analysis_data(dataset,root); stopifnot(all(is.finite(d$Z)),all(is.finite(d$Y)),all(is.finite(d$conf)))
  if(outcome_jitter > 0) {
    set.seed(jitter_seed)
    d$Y_original <- d$Y
    d$Y <- d$Y + runif(length(d$Y), -outcome_jitter, outcome_jitter)
  }
  selection <- NULL
  if(!is.null(fixed_components)) {
    source(file.path(root,'cv_support/cv_fpca.R'))
    fpca <- fpca_fixed(d$Z,fixed_components)
    fpca$target <- NA_real_
    out <- file.path(root,d$folder,paste0('results_fixed_fpc',fixed_components))
  } else if(is.null(cv_seed)) {
    out <- file.path(root,d$folder,paste0('results_pve',100*d$pve))
    fpca <- select_fpca_pve(d$Z,d$pve)
  } else {
    source(file.path(root,'cv_support/cv_fpca.R'))
    selection <- select_fpca_cv(d$Z,d$Y,d$conf,folds=10L,seed=cv_seed,min_pve=cv_min_pve)
    fpca <- selection$fpca
    fpca$target <- NA_real_
    out <- file.path(root,d$folder,paste0('results_cv_seed',cv_seed))
  }
  if(shared_weights && is.null(fixed_components)) out <- file.path(root,d$folder,'results_final')
  if(outcome_jitter > 0) {
    out <- paste0(out, '_jitter', outcome_jitter, '_seed', jitter_seed)
  }
  dir.create(out,showWarnings=FALSE)
  cat(dataset,'N',length(d$Y),'grid',ncol(d$Z),'selected',fpca$L,'actual PVE',fpca$explained_variance,'\n')
  if(!is.null(fixed_components)) {
    cat("Fixed FPC dimension:",fixed_components,"\n")
  } else if(is.null(selection)) {
    write.csv(data.frame(component=seq_along(fpca$eigenvalues),eigenvalue=fpca$eigenvalues,
      cumulative_pve=fpca$cumulative_pve,retained=seq_along(fpca$eigenvalues)<=fpca$L),file.path(out,'PVE_selection.csv'),row.names=FALSE)
  } else {
    saveRDS(selection,file.path(out,'CV_selection.rds'))
    write.csv(data.frame(components=selection$candidates,mse=selection$mse,
      cumulative_pve=fpca$cumulative_pve[selection$candidates]),file.path(out,'CV_Loss.csv'),row.names=FALSE)
    write.csv(data.frame(input_row=d$rows,fold=selection$fold_id),file.path(out,'CV_Folds.csv'),row.names=FALSE)
    cat('10-fold outcome-regression MSE CV; seed',cv_seed,'\n')
  }
  slope_taus <- if(dataset=='MIMIC') c(.60,.75,.90) else c(.25,.5,.75)
  if(!is.null(display_taus)) slope_taus <- display_taus
  taus <- sort(unique(round(c(seq(.1,.9,.05),slope_taus,if(dataset=='MIMIC') c(.86,.94)),4)))
  result <- list(dataset=dataset,data=d,fpca=fpca,selection=selection,fixed_components=fixed_components,shared_weights=shared_weights,plot_effect_scale=if(dataset=='MIMIC')100 else 1,taus=taus,slope_taus=slope_taus,methods=list())
  if(outcome_jitter > 0) result$jitter <- list(half_width=outcome_jitter, seed=jitter_seed)
  for(method in c('para','np')) {
    cat(dataset,method,'functional weights\n'); fw <- estimate_weights(fpca$scr,d$conf,method)
    ffit <- lapply(taus,function(tau)quantreg::rq(d$Y~fpca$scr,tau=tau,weights=fw$w))
    fcoef <- do.call(cbind,lapply(ffit,coef))
    qte <- fpca$efn%*%fcoef[-1,,drop=FALSE]
    afit <- lm(d$Y~fpca$scr,weights=fw$w); ate <- drop(fpca$efn%*%coef(afit)[-1])
    if(shared_weights) {
      cat(dataset,method,'vector regression reuses functional weights\n')
      vw <- fw
    } else {
      cat(dataset,method,'full-vector weights\n'); vw <- estimate_weights(d$Z,d$conf,method)
    }
    saveRDS(list(functional=fw,vector=vw),file.path(out,paste0('weights_',method,'.rds')))
    cat(dataset,method,'full-vector ridge QR\n')
    vec <- vector_ridge_cv(d$Z,d$Y,vw$w,slope_taus)
    result$methods[[method]] <- list(functional_weights=fw,vector_weights=vw,
       qte=qte,intercept=fcoef[1,],ate=ate,vector=vec)
    saveRDS(result,file.path(out,'analysis_in_progress.rds'))
  }
  if(bootstrap_reps > 0L) {
    source(file.path(root,'cv_support/cv_fpca.R'))
    source(file.path(root,'analysis_support/bootstrap.R'))
    result$bootstrap <- bootstrap_effect_curves(result, bootstrap_reps, bootstrap_seed, level=bootstrap_level)
  }
  result$completed_at <- as.character(Sys.time())
  saveRDS(result,file.path(out,'analysis_results.rds')); unlink(file.path(out,'analysis_in_progress.rds'))
  source(file.path(root,'analysis_support/plots.R'))
  render_results(result,out,format=plot_format,common_slope_axis=common_slope_axis)
  cat('COMPLETE',dataset,out,'\n'); invisible(result)
}
