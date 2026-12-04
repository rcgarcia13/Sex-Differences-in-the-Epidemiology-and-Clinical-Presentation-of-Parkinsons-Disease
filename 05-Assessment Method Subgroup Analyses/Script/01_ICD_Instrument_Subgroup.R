if (!requireNamespace('metafor', quietly=TRUE)) stop('Run install.packages("metafor") first.')
dir.create('Results', showWarnings=FALSE)
counts <- read.csv('ICD_MetaAnalysis_v3.csv', check.names=FALSE, stringsAsFactors=FALSE)
names(counts) <- trimws(names(counts))
k <- counts[counts$studlab == 'Kovacs et al., 2016', , drop=FALSE]
stopifnot(nrow(k)==1L, k[['m.events']]==78, k[['m.n']]==361, k[['f.events']]==52, k[['f.n']]==260)
audit <- read.csv('ICD_Study_Instruments_Source_Audit.csv', fileEncoding='UTF-8-BOM', stringsAsFactors=FALSE)
stopifnot(nrow(counts)==10L, nrow(audit)==10L, !anyDuplicated(counts$studlab), !anyDuplicated(audit$Study), setequal(counts$studlab,audit$Study))
audit <- audit[match(counts$studlab,audit$Study),,drop=FALSE]
stopifnot(identical(counts$studlab,audit$Study))
stopifnot(all(audit$Include_in_moderator %in% c('Yes','No')))
full_audit <- cbind(counts,audit[,-1,drop=FALSE])
keep <- audit$Include_in_moderator == 'Yes'
stopifnot(sum(keep)==10L, all(keep))
counts <- counts[keep,,drop=FALSE]
audit <- audit[keep,,drop=FALSE]
lev <- c('QUIP-family assessment','Other ascertainment methods')
counts$Assessment_group <- factor(audit$Assessment_group, levels=lev)
stopifnot(!anyNA(counts$Assessment_group), identical(as.integer(table(counts$Assessment_group)),c(4L,6L)))
cols <- c('m.events','m.n','f.events','f.n')
stopifnot(all(cols %in% names(counts)))
for (nm in cols) counts[[nm]] <- as.numeric(counts[[nm]])
stopifnot(!anyNA(counts[cols]), all(counts[['m.events']]>0), all(counts[['f.events']]>0), all(counts[['m.events']]<=counts[['m.n']]), all(counts[['f.events']]<=counts[['f.n']]))
dat <- metafor::escalc(measure='RR', ai=counts[['m.events']], bi=counts[['m.n']]-counts[['m.events']], ci=counts[['f.events']], di=counts[['f.n']]-counts[['f.events']], data=counts)
fit <- function(d) metafor::rma(yi, vi, mods=~Assessment_group, data=d, method='REML', test='knha', btt=2)
stopifnot(nrow(dat)==nrow(counts), identical(as.character(dat$studlab),as.character(counts$studlab)))
primary <- fit(dat)
get_groups <- function(m,d) {
  X <- model.matrix(~Assessment_group, data=data.frame(Assessment_group=factor(lev,levels=lev)))
  pr <- predict(m,newmods=X[,-1,drop=FALSE],transf=exp)
  data.frame(Outcome='ICD',Assessment_group=lev,Studies=as.integer(table(d$Assessment_group)),RR=as.numeric(pr$pred),CI95_low=as.numeric(pr$ci.lb),CI95_high=as.numeric(pr$ci.ub))
}
groups <- get_groups(primary,dat)
summary_row <- function(m,d) data.frame(Outcome='ICD',Studies=nrow(d),Subgroups=length(lev),Model='REML random-effects categorical meta-regression',Inference='Knapp-Hartung',Moderator_F=as.numeric(m$QM),Moderator_df1=length(lev)-1L,Moderator_df2=m$k-m$p,Moderator_p_value=as.numeric(m$QMp),Residual_tau2=m$tau2,Residual_I2_percent=m$I2,Pseudo_R2_percent=m$R2)
results <- summary_row(primary,dat)


rows <- vector('list', nrow(dat))
for (i in seq_len(nrow(dat))) {
  d <- dat[-i, , drop=FALSE]
  warning_messages <- character()
  m <- tryCatch(withCallingHandlers(fit(d), warning=function(w) {
    warning_messages <<- c(warning_messages, conditionMessage(w))
    invokeRestart('muffleWarning')
  }), error=function(e) e)
  if (inherits(m, 'error')) {
    row <- results[1, , drop=FALSE]
    row$Studies <- nrow(d)
    row$Moderator_df2 <- NA_integer_
    for (nm in c('Moderator_F','Moderator_p_value','Residual_tau2','Residual_I2_percent','Pseudo_R2_percent')) row[[nm]] <- NA_real_
    status <- paste('ERROR:', conditionMessage(m))
  } else {
    row <- summary_row(m,d)
    status <- 'OK'
  }
  rows[[i]] <- data.frame(Omitted_study=as.character(dat$studlab[i]), Status=status,
                          Warnings=paste(warning_messages,collapse='; '),row,check.names=FALSE)
}
loo <- do.call(rbind,rows)

draw_forest <- function(){
  old <- par(mar=c(4.5,0.7,4,0.7), family='sans', xaxs='i', yaxs='i')
  on.exit(par(old))
  order_i <- order(dat$Assessment_group,dat$studlab)
  rr <- exp(dat$yi)
  lo <- exp(dat$yi-qnorm(.975)*sqrt(dat$vi))
  hi <- exp(dat$yi+qnorm(.975)*sqrt(dat$vi))
  lim <- range(log(c(lo,hi,groups$CI95_low,groups$CI95_high,1)))
  pad <- max(diff(lim),0.5)*0.06
  lim <- lim+c(-pad,pad)
  scale_x <- function(x) .43+.30*(x-lim[1])/diff(lim)
  rows <- nrow(dat)+2*length(lev)+1
  y <- rows
  plot(NA_real_,xlim=c(0,1),ylim=c(0,rows+1),axes=FALSE,xlab='',ylab='')
  segments(scale_x(0),0,scale_x(0),rows-.5,lty=2,col='grey50',lwd=1.3)
  ticks <- pretty(lim,n=4)
  ticks <- ticks[ticks>=lim[1] & ticks<=lim[2]]
  segments(.43,0,.73,0,lwd=1.2)
  axis(1,at=scale_x(ticks),labels=format(signif(exp(ticks),2),trim=TRUE),cex.axis=.9,lwd=0,lwd.ticks=1.2)
  mtext('Male-to-female risk ratio (log scale)',side=1,line=2.8,at=.58,cex=.9)
  title(main='ICD by assessment approach',line=2.1,cex.main=1.15)
  mtext(sprintf('Omnibus moderator P = %.3g; shared residual tau^2 (REML)',primary$QMp),side=3,line=.45,cex=.85)
  text(.01,y,'Study / assessment approach',adj=0,font=2,cex=.9)
  text(.99,y,'RR [95% CI]',adj=1,font=2,cex=.9)
  y <- y-1
  for(g in lev){
    text(.01,y,g,adj=0,font=2,cex=.9)
    y <- y-1
    for(i in order_i[dat$Assessment_group[order_i]==g]){
      segments(scale_x(log(lo[i])),y,scale_x(log(hi[i])),y,lwd=1.5)
      points(scale_x(log(rr[i])),y,pch=15,cex=.85)
      text(.02,y,dat$studlab[i],adj=0,cex=.9)
      text(.99,y,sprintf('%.2f [%.2f, %.2f]',rr[i],lo[i],hi[i]),adj=1,cex=.9)
      y <- y-1
    }
    a <- groups[match(g,groups$Assessment_group),]
    polygon(scale_x(log(c(a$CI95_low,a$RR,a$CI95_high,a$RR))),c(y,y+.27,y,y-.27),col='grey25',border='black')
    text(.02,y,'Subgroup mean',adj=0,font=2,cex=.9)
    text(.99,y,sprintf('%.2f [%.2f, %.2f]',a$RR,a$CI95_low,a$CI95_high),adj=1,font=2,cex=.9)
    y <- y-1
  }
}


tryCatch(write.csv(full_audit,'Results/ICD_Instrument_Study_Eligibility_Audit.csv',row.names=FALSE),error=function(e) message('Eligibility audit could not be saved: ',conditionMessage(e)))
tryCatch(write.csv(cbind(counts[,c('studlab',cols),drop=FALSE],yi=dat$yi,vi=dat$vi,audit[,-1,drop=FALSE]),
          'Results/ICD_Instrument_Studies_Included.csv',row.names=FALSE),
          error=function(e) message('Study audit could not be saved: ', conditionMessage(e)))
save_forest <- function(path, device) {
  tryCatch({
    height <- max(7.5, 2.3 + .32*(nrow(dat)+2*length(lev)+1))
    if (device == 'pdf') grDevices::pdf(path,width=12,height=height,pointsize=16,family='sans')
    else grDevices::png(path,width=12,height=height,units='in',res=600,pointsize=16,bg='white')
    on.exit(grDevices::dev.off(),add=TRUE)
    draw_forest()
  }, error=function(e) message('Forest plot could not be saved: ', conditionMessage(e)))
}
save_forest('Results/ICD_Instrument_Subgroup_Forest.pdf','pdf')
save_forest('Results/ICD_Instrument_Subgroup_Forest.png','png')
tryCatch(capture.output(print(primary),print(groups),print(loo),sessionInfo(),
               file='Results/ICD_Instrument_Subgroup_Model.txt'),
         error=function(e) message('Model report could not be saved: ', conditionMessage(e)))

stopifnot(nrow(results)==1L, nrow(groups)==2L, nrow(loo)==10L,
          !anyDuplicated(loo$Omitted_study))
outputs <- list(
  ICD_Instrument_Subgroup_Results.csv = results,
  ICD_Instrument_Subgroup_Estimates.csv = groups,
  ICD_Instrument_Leave_One_Out.csv = loo
)
for (nm in names(outputs)) {
  out <- file.path('Results', nm)
  write.csv(outputs[[nm]], out, row.names=FALSE)
  stopifnot(file.exists(out), nrow(read.csv(out, check.names=FALSE))==nrow(outputs[[nm]]))
}
print(results,row.names=FALSE)
print(groups,row.names=FALSE)
print(loo[,c('Omitted_study','Status','Moderator_p_value')],row.names=FALSE)
if (any(loo$Status!='OK')) warning('One or more leave-one-out models failed; inspect Status and Warnings in the leave-one-out CSV.')
