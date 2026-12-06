open_analysis_plot <- function(out, name, width, height, format) {
  path <- file.path(out, paste0(name, '.', format))
  switch(format,
    pdf = pdf(path, width=width/120, height=height/120),
    png = png(path, width=width, height=height, res=120),
    stop("Unsupported plot format: ", format))
}
# Only graphics/export: can re-render a completed analysis without refitting.
plot_description <- function(d,out,format='png') {
  taus <- seq(.1,.9,.1)
  obs <- data.frame(tau=taus,empirical_quantile=as.numeric(quantile(d$Y,taus,type=7,names=FALSE)))
  open_analysis_plot(out,'treatment_outcome',1000,500,format)
  par(mfrow=c(1,2),mar=c(5,5,3,1))
  plot(d$grid,d$Z[1,],type='l',col=rgb(0,0,0,.06),lwd=.5,
       xlab=d$xlab,ylab=d$treatment,ylim=range(d$Z),bty='l',main='')
  if(nrow(d$Z)>1)for(i in 2:nrow(d$Z))lines(d$grid,d$Z[i,],col=rgb(0,0,0,.06),lwd=.5)

  plot(obs$tau,obs$empirical_quantile,type='b',pch=16,col='black',lwd=2,
       xlab=expression(paste('Quantile level ',tau)),ylab=d$outcome,main='',xaxt='n',bty='l')
  if(d$folder=='mimic_realdata') abline(h=c(0,.3),lty=2,col='gray45')
  axis(1,at=taus,labels=taus); dev.off()
  write.csv(obs,file.path(out,'observed_Y_quantiles.csv'),row.names=FALSE)
  obs
}
plot_surfaces <- function(r,out,method,format='png') {
  d <- r$data; m <- r$methods[[method]]
  effect_scale <- if(r$dataset=='MIMIC')100 else 1
  b <- effect_scale*m$qte; a <- matrix(effect_scale*m$ate,nrow=ncol(d$Z),ncol=length(r$taus)); dif <- b-a
  for(panel in c('view1','view2','difference')) {
    open_analysis_plot(out,paste0('surface_',method,'_',panel),800,600,format)
    par(mar=c(2,4,1,if(panel=='view2')6 else 2),oma=c(0,0,0,0),xpd=NA)
    difference <- panel=='difference'; theta <- if(panel=='view2')125 else 35; phi <- if(panel=='view2')25 else 25
    z <- if(difference) dif else b
    zlim <- if(!difference)range(c(b,a)) else if(r$dataset=='EEG')range(c(dif,0)) else range(dif)
    if(diff(zlim)<1e-10) zlim <- zlim+c(-1e-8,1e-8)
    zlab <- if(!difference)'Treatment Effect' else 'FQTE - FATE'
    if(effect_scale!=1) zlab <- paste0('100 x ',zlab)
    projection <- plot3D::persp3D(x=d$grid,y=r$taus,z=z,theta=theta,phi=phi,expand=.6,
      colvar=NULL,col='gray90',border=NA,shade=.1,ticktype='detailed',axes=TRUE,
      xlab=d$xlab,ylab='Quantile Level',zlab=zlab,bty='b',col.panel=NA,col.grid=NA,zlim=zlim)
    if(!difference) {
      overlay <- a
      plot3D::persp3D(x=d$grid,y=r$taus,z=overlay,colvar=NULL,col='gray30',alpha=.3,border=NA,add=TRUE)
    }
    dev.off()
  }
}
plot_slopes <- function(r,out,headroom=1,format='png',common_axis=FALSE) {
  d <- r$data; idx <- match(round(r$slope_taus,4),round(r$taus,4))
  effect_scale <- if(r$dataset=='MIMIC')100 else 1
  bounds <- r$bootstrap$bounds
  if(!is.null(bounds)) ci_label <- sprintf("_CI%g",100*r$bootstrap$diagnostics$level[1L])
  if(common_axis) {
    shared_range <- range(0,r$methods$para$qte[,idx],r$methods$np$qte[,idx],bounds)
  }
  open_analysis_plot(out,'slope_comparison_2D',1500,500,format)
  par(mfrow=c(1,3),mar=c(5,5,3,1))
  tables <- list()
  for(j in seq_along(idx)) {
    a <- r$methods$para$qte[,idx[j]]; b <- r$methods$np$qte[,idx[j]]
    va <- r$methods$para$vector$curve_beta[,j]; vb <- r$methods$np$vector$curve_beta[,j]
    show_vector <- FALSE
    yr <- if(show_vector) range(c(a,b,va,vb,0)) else range(c(a,b,0))
    if(!is.null(bounds)) {
      yr <- range(yr, lapply(bounds, function(ci) c(ci$lower[,j],ci$upper[,j])))
    }
    if(common_axis) yr <- shared_range
    margin <- max(diff(yr)*.04,1e-8)
    plot(d$grid,effect_scale*a,type='l',col='black',lwd=2,xlab=d$xlab,
         ylab=if(effect_scale==100) expression(100 %*% hat(beta)(t)) else expression(hat(b)(t)),
         ylim=effect_scale*(yr+c(-margin,headroom*margin)),main=bquote(tau==.(r$slope_taus[j])),cex.main=1.5,bty='l',yaxs='i')
    abline(h=0,lty=2,col='gray45',lwd=1)
    if(!is.null(bounds)) {
      for(method in c('para','np')) {
        color <- if(method=='para') 'black' else 'gray60'
        lines(d$grid,effect_scale*bounds[[method]]$lower[,j],col=color,lwd=1)
        lines(d$grid,effect_scale*bounds[[method]]$upper[,j],col=color,lwd=1)
      }
    }
    lines(d$grid,effect_scale*a,col='black',lwd=2)
    lines(d$grid,effect_scale*b,col='gray60',lwd=2)
    if(show_vector) {
      points(d$grid,vb,col='gray60',pch=17,cex=.85)
      points(d$grid,va,col='black',pch=16,cex=.45)
      legend('topright',legend=c('Func-Np','Func-Para','Vec-Np','Vec-Para'),
        col=c('gray60','black','gray60','black'),lty=c(1,1,NA,NA),
        lwd=c(2,2,NA,NA),pch=c(NA,NA,17,16),pt.cex=c(NA,NA,.85,.45),bty='n',cex=.85)
    } else {
      legend('topright',legend=c('Np','Para'),col=c('gray60','black'),
        lty=1,lwd=2,bty='n',cex=.85)
    }
    tables[[j]] <- data.frame(grid=d$grid,tau=r$slope_taus[j],Func_Np=b,Func_Para=a,Vec_Np=vb,Vec_Para=va)
    if(!is.null(bounds)) for(method in c('para','np')) {
      label <- if(method=='para') 'Func_Para' else 'Func_Np'
      tables[[j]][[paste0(label,ci_label,'_lower')]] <- bounds[[method]]$lower[,j]
      tables[[j]][[paste0(label,ci_label,'_upper')]] <- bounds[[method]]$upper[,j]
    }
  }
  dev.off(); do.call(rbind,tables)
}
render_results <- function(r,out,format='png',common_slope_axis=FALSE) {
  options(bitmapType=if(capabilities('aqua'))'quartz' else 'cairo')
  obs <- plot_description(r$data,out,format=format)
  for(method in c('np','para'))plot_surfaces(r,out,method,format=format)
  slopes <- plot_slopes(r,out,format=format,common_axis=common_slope_axis)
  write.csv(slopes,file.path(out,'slope_comparison_2D.csv'),row.names=FALSE)
  selection <- data.frame(dataset=r$dataset,n=length(r$data$Y),full_vector_dimension=ncol(r$data$Z),
     pve_threshold=r$fpca$target,selected_components=r$fpca$L,actual_pve=r$fpca$explained_variance)
  if(!is.null(r$selection)) {
    selection$selection_method <- '10-fold outcome-regression MSE CV'
    selection$seed <- r$selection$seed
    selection$folds <- r$selection$folds
    if(!is.null(r$selection$min_pve)) selection$candidate_min <- min(r$selection$candidates)
    selection$candidate_max <- max(r$selection$candidates)
  }
  if(!is.null(r$fixed_components)) selection$selection_method <- "Fixed FPC dimension"
  if(!is.null(r$jitter)) {
    selection$jitter_half_width <- r$jitter$half_width
    selection$jitter_seed <- r$jitter$seed
  }
  selection$plot_effect_multiplier <- if(r$dataset=='MIMIC')100 else 1
  if(isTRUE(r$shared_weights)) selection$weight_scheme <- 'Shared FPC-based weights for functional and vector regression'
  diag <- do.call(rbind,lapply(c('para','np'),function(method) {
    do.call(rbind,lapply(c('functional','vector'),function(kind) {
      w <- r$methods[[method]][[paste0(kind,'_weights')]]
      data.frame(method=method,representation=kind,dimension=w$dimension,ESS=w$ess,
                 minimum=min(w$w),maximum=max(w$w),sum=sum(w$w),convergence=w$convergence,
                 gradient_max=w$gradient_max,time_seconds=w$time_seconds,
                 clipped_fraction=if(is.null(w$clipped_fraction))NA_real_ else w$clipped_fraction,
                 theta=if(is.null(w$theta))NA_real_ else w$theta)
    }))
  }))
  cv <- do.call(rbind,lapply(c('para','np'),function(method)cbind(method=method,r$methods[[method]]$vector$cv)))
  solver <- do.call(rbind,lapply(c('para','np'),function(method)do.call(rbind,lapply(seq_along(r$slope_taus),function(j) {
    f <- r$methods[[method]]$vector$fits[[j]]
    data.frame(method=method,tau=r$slope_taus[j],lambda=f$lambda,boundary=f$boundary,
               status=f$info$status,iterations=f$info$iter,dual_feasibility_residual=f$info$prim_res,
               relative_duality_gap=f$info$dual_res,duality_gap=f$info$duality_gap)
  }))))
  weights <- data.frame(input_row=r$data$rows,Func_Np=r$methods$np$functional_weights$w,
    Func_Para=r$methods$para$functional_weights$w,Vec_Np=r$methods$np$vector_weights$w,
    Vec_Para=r$methods$para$vector_weights$w)
  surfaces <- do.call(rbind,lapply(c('para','np'),function(method) {
    data.frame(method=method,grid=rep(r$data$grid,length(r$taus)),tau=rep(r$taus,each=length(r$data$grid)),
      QTE=as.vector(r$methods[[method]]$qte),ATE=rep(r$methods[[method]]$ate,length(r$taus)),
      difference=as.vector(r$methods[[method]]$qte)-rep(r$methods[[method]]$ate,length(r$taus)))
  }))
  rawvec <- do.call(rbind,lapply(c('para','np'),function(method)data.frame(method=method,
      grid=rep(r$data$grid,3),tau=rep(r$slope_taus,each=length(r$data$grid)),
      raw_vector_coefficient=as.vector(r$methods[[method]]$vector$beta),
      plotted_coefficient=as.vector(r$methods[[method]]$vector$curve_beta))))
  tables <- list(Selection=selection,Slopes_2D=slopes,Surfaces_3D=surfaces,Weights=weights,
      Weight_diagnostics=diag,Ridge_lambda_CV=cv,Ridge_solver=solver,Vector_coefficients=rawvec,Observed_Y=obs)
  if(!is.null(r$selection)) {
    tables$CV_Loss <- data.frame(components=r$selection$candidates,mse=r$selection$mse,
      cumulative_pve=r$fpca$cumulative_pve[r$selection$candidates])
    tables$CV_Folds <- data.frame(input_row=r$data$rows,fold=r$selection$fold_id)
  }
  if(!is.null(r$bootstrap)) tables$Bootstrap_diagnostics <- r$bootstrap$diagnostics
  for(nm in names(tables))write.csv(tables[[nm]],file.path(out,paste0(nm,'.csv')),row.names=FALSE)
  workbook <- if(!is.null(r$fixed_components)) paste0(r$dataset,"_Results_fixed_fpc",r$fixed_components,".xlsx") else if(is.null(r$selection)) paste0(r$dataset,'_Results_PVE',100*r$fpca$target,'.xlsx') else paste0(r$dataset,'_Results_CV_seed',r$selection$seed,'.xlsx')
  openxlsx::write.xlsx(tables,file.path(out,workbook),overwrite=TRUE)
  cat('Saved 8', toupper(format), 'figures and numeric results\n')
}
