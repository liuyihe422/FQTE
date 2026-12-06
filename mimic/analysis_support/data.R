load_analysis_data <- function(dataset,root) {
  if(dataset=='EEG') {
    d <- read.csv(file.path(root,'eeg_realdata/EEG_data.csv'))
    cols <- grep('^asymm_CS1_F4mF3_norm\\.Hz',names(d),value=TRUE)
    Z <- as.matrix(d[,cols]); ok <- d$qc_val%in%c('Good','Acceptable') & complete.cases(Z)
    Z <- Z[ok,,drop=FALSE]; Y <- d$qids_eval_total[ok]
    C <- cbind(age=d$age_evaluation[ok]-mean(d$age_evaluation[ok]),sex=d$sex[ok],
               ehi=d$ehi_result[ok]-mean(d$ehi_result[ok]))
    list(Z=Z,Y=Y,conf=C,rows=which(ok),grid=seq(4,31.75,length.out=ncol(Z)),
         pve=.8,folder='eeg_realdata',xlab='Frequency (Hz)',treatment='Frontal Asymmetry',outcome='QIDS score')
  } else {
    d <- read.csv(file.path(root,'mimic_realdata/MIMIC_HR0_24_Cr24_72_Baseline.csv'))
    stopifnot(nrow(d)>0L,!anyDuplicated(d$subject_id),all(d$CKD_history%in%c(0,1)))
    Z <- as.matrix(d[,paste0('HR_',0:24)])
    C <- cbind(age=d$age,sex=d$sex,Baseline_Creatinine=d$Baseline_Creatinine,CKD=d$CKD_history)
    stopifnot(all(complete.cases(d$Delta_Creatinine,C,Z)))
    C[,c('age','Baseline_Creatinine')] <- scale(C[,c('age','Baseline_Creatinine')],scale=FALSE)
    list(Z=Z,Y=d$Delta_Creatinine,conf=C,rows=seq_len(nrow(d)),grid=0:24,
         subject_id=d$subject_id,stay_id=d$stay_id,pve=NA_real_,folder='mimic_realdata',
         xlab='Time (h)',treatment='Heart Rate (bpm)',outcome='creatinine change (mg/dL)')
  }
}
select_fpca_pve <- function(Z,pve) {
  centered <- sweep(Z,2,colMeans(Z),'-')
  eg <- eigen(crossprod(centered)/(nrow(Z)-1),symmetric=TRUE)
  values <- pmax(eg$values,0); cumulative <- cumsum(values)/sum(values)
  L <- which(cumulative>=pve)[1]
  efn <- eg$vectors[,seq_len(L),drop=FALSE]*sqrt(ncol(Z))
  list(L=L,target=pve,explained_variance=cumulative[L],cumulative_pve=cumulative,
       eigenvalues=values,mu=colMeans(Z),efn=efn,scr=centered%*%efn/ncol(Z))
}
