if (!requireNamespace('metafor', quietly=TRUE)) stop('Install metafor first: install.packages("metafor")')
if (!file.exists('audit.csv')) stop('Open the extracted .Rproj before sourcing.')
dir.create('out', showWarnings=FALSE)
audit <- read.csv('audit.csv', fileEncoding='UTF-8-BOM', stringsAsFactors=FALSE, check.names=FALSE, na.strings=c('', 'NA'))
audit$Use_in_model <- tolower(as.character(audit$Use_in_model)) == 'true'
stopifnot(nrow(audit)==21L, !anyDuplicated(audit[c('Outcome','Study')]), !anyNA(audit$Use_in_model))
expected <- c(Depression=16L)
stopifnot(identical(sort(unique(audit$Outcome[audit$Use_in_model])),sort(names(expected))))
all_outcomes <- 'Depression'
fit <- function(d) {
  d$Duration5 <- (d$Mean_duration_years - 5) / 5
  metafor::rma(yi, vi, mods=~Duration5, data=d, method='REML', test='knha')
}
summarize_fit <- function(m, outcome, n_primary, d) {
  b <- as.numeric(m$b[2,1]); lo <- as.numeric(m$ci.lb[2]); hi <- as.numeric(m$ci.ub[2]); binary <- outcome!='MoCA'
  data.frame(Outcome=outcome, Primary_studies=n_primary, Studies=as.integer(m$k),
    Effect_scale=if(binary) 'Log male:female RR' else 'Male minus female mean MoCA points',
    Moderator='Study-level mean disease duration, per 5 years', Model='REML; Knapp-Hartung',
    Beta_per_5_years=b, CI95_low_beta=lo, CI95_high_beta=hi,
    RR_multiplier_per_5_years=if(binary) exp(b) else NA_real_,
    RR_multiplier_CI95_low=if(binary) exp(lo) else NA_real_, RR_multiplier_CI95_high=if(binary) exp(hi) else NA_real_,
    Moderator_p_value=as.numeric(m$pval[2]), Residual_tau2=as.numeric(m$tau2), Residual_I2_percent=as.numeric(m$I2),
    Residual_QE=as.numeric(m$QE), Residual_QE_df=as.integer(m$k-m$p), Residual_QE_p_value=as.numeric(m$QEp),
    Pseudo_R2_percent=as.numeric(m$R2), Min_duration_years=min(d$Mean_duration_years), Max_duration_years=max(d$Mean_duration_years),
    Analysis_status=if(m$k==9) 'Exploratory (9 studies)' else 'Exploratory moderator analysis', stringsAsFactors=FALSE)
}
results <- list(); loo <- list(); reports <- list()
audit$yi <- NA_real_; audit$vi <- NA_real_
for (o in all_outcomes) {
  base <- if(o=='MoCA') 'Cognitive' else o
  d <- read.csv('data.csv', check.names=FALSE, stringsAsFactors=FALSE)
  names(d) <- tolower(gsub('[.[:space:]]+','_',trimws(names(d))))
  ai <- which(audit$Outcome==o); a <- audit[ai,,drop=FALSE]
  stopifnot(!anyDuplicated(d$studlab), nrow(d)==nrow(a), setequal(d$studlab,a$Study))
  d <- d[match(a$Study,d$studlab),,drop=FALSE]
  stopifnot(identical(as.character(d$studlab),as.character(a$Study)))
  if(o=='MoCA') {
    stopifnot(all(d$n_male==a$N_male), all(d$n_female==a$N_female), all(d$sd_male>0), all(d$sd_female>0))
    d <- metafor::escalc(measure='MD',m1i=mean_male,sd1i=sd_male,n1i=n_male,m2i=mean_female,sd2i=sd_female,n2i=n_female,data=d)
  } else {
    stopifnot(all(d$m_n==a$N_male),all(d$f_n==a$N_female),all(d$m_events>=0),all(d$f_events>=0),all(d$m_events<=d$m_n),all(d$f_events<=d$f_n))
    if(o %in% names(expected)) stopifnot(all(d$m_events>0),all(d$f_events>0))
    d <- metafor::escalc(measure='RR',ai=m_events,bi=m_n-m_events,ci=f_events,di=f_n-f_events,data=d,add=0.5,to='only0',drop00=TRUE)
  }
  audit$yi[ai] <- d$yi; audit$vi[ai] <- d$vi
  d$Mean_duration_years <- a$Mean_duration_years
  if(!(o %in% names(expected))) {stopifnot(sum(a$Use_in_model)==0); next}
  inc <- d[a$Use_in_model,,drop=FALSE]
  stopifnot(nrow(inc)==expected[[o]],nrow(inc)>=9,all(is.finite(inc$Mean_duration_years)),all(inc$Mean_duration_years>=0),all(is.finite(inc$yi)),all(is.finite(inc$vi)),all(inc$vi>0))
  model <- fit(inc)
  results[[o]] <- summarize_fit(model,o,nrow(d),inc)
  reports[[o]] <- c(paste('Outcome:',o),capture.output(summary(model)))
  for(i in seq_len(nrow(inc))) {
    sub <- inc[-i,,drop=FALSE]; warn <- character()
    mm <- tryCatch(withCallingHandlers(fit(sub),warning=function(w){warn <<- c(warn,conditionMessage(w)); invokeRestart('muffleWarning')}),error=function(e)e)
    if(inherits(mm,'error')) {
      row <- results[[o]][1,]; row[1,] <- NA; row$Outcome <- o; row$Primary_studies <- nrow(d); row$Studies <- nrow(sub); err <- conditionMessage(mm)
    } else {row <- summarize_fit(mm,o,nrow(d),sub); err <- ''}
    row$Excluded_study <- inc$studlab[i]; row$Warning <- paste(warn,collapse=' | '); row$Error <- err
    row$Analysis_status <- 'Leave-one-out influence diagnostic only'
    loo[[length(loo)+1L]] <- row
  }
}
r <- do.call(rbind,results); l <- do.call(rbind,loo)
stopifnot(nrow(r)==1L,nrow(l)==16L,all(r$Studies>=9))
write.csv(r,'out/Dep_fit.csv',row.names=FALSE,na='')
write.csv(audit,'out/Dep_audit.csv',row.names=FALSE,na='')
write.csv(l,'out/Dep_loo.csv',row.names=FALSE,na='')
writeLines(c('Study-level disease-duration meta-regression; exploratory; no individual-level sex interaction inference.',
 'Duration is symptom-onset based when both onset and diagnosis are available; otherwise use reported study duration. Diagnosis-only values are flagged.',
 'No median substitutions or imputation; effect sizes calculated from the supplied outcome data.',
 '', unlist(reports), '', capture.output(sessionInfo())), 'out/Dep_report.txt')
