if (!requireNamespace("metafor", quietly=TRUE)) stop('Install metafor: install.packages("metafor")')
if (!file.exists("ICD_Study_Dopamine_Agonist_Source_Audit.csv")) stop("Open the extracted RStudio project before sourcing.")
dir.create("Results", showWarnings=FALSE)
counts <- read.csv("ICD_MetaAnalysis_v3.csv", check.names=FALSE, stringsAsFactors=FALSE)
audit <- read.csv("ICD_Study_Dopamine_Agonist_Source_Audit.csv", stringsAsFactors=FALSE, na.strings=c("", "NA"))
stopifnot(nrow(counts)==10L, nrow(audit)==10L, !anyDuplicated(counts$studlab),
          !anyDuplicated(audit$Study), setequal(counts$studlab,audit$Study))
audit <- audit[match(counts$studlab,audit$Study),,drop=FALSE]
stopifnot(identical(counts$studlab,audit$Study), all(audit$Include_in_moderator %in% c("Yes","No")))
keep <- audit$Include_in_moderator=="Yes"
stopifnot(sum(keep)==8L, all(is.finite(audit$DA_exposure_percent[keep])),
          all(audit$DA_exposure_percent[keep]>=0 & audit$DA_exposure_percent[keep]<=100))
cols <- c("m.events","m.n","f.events","f.n")
stopifnot(all(cols %in% names(counts)), all(vapply(counts[cols],is.numeric,logical(1))),
          !anyNA(counts[cols]), all(counts$m.n>0), all(counts$f.n>0),
          all(counts$m.events>0), all(counts$f.events>0),
          all(counts$m.events<=counts$m.n), all(counts$f.events<=counts$f.n))
all_dat <- metafor::escalc(measure="RR", ai=m.events, bi=m.n-m.events,
                          ci=f.events, di=f.n-f.events, data=counts,
                          add=0.5, to="only0", drop00=TRUE)
stopifnot(all(is.finite(all_dat$yi)), all(is.finite(all_dat$vi)), all(all_dat$vi>0))
audit <- cbind(audit, counts[cols], yi=all_dat$yi, vi=all_dat$vi)
all_dat$DA_exposure_percent <- audit$DA_exposure_percent
dat <- all_dat[keep,,drop=FALSE]
fit <- function(d) {
  d$DA10 <- (d$DA_exposure_percent-50)/10
  metafor::rma(yi, vi, mods=~DA10, data=d, method="REML", test="knha", btt=2)
}
summarize_fit <- function(m,d,analysis) {
  b <- as.numeric(m$b[2,1]); lo <- as.numeric(m$ci.lb[2]); hi <- as.numeric(m$ci.ub[2])
  data.frame(Outcome="ICD", Analysis=analysis, Primary_studies=nrow(counts), Studies=as.integer(m$k),
    Effect_scale="Log male:female RR", Moderator="DA exposure per 10 percentage points",
    Model="REML; Knapp-Hartung", Beta_per_10_percentage_points=b,
    CI95_low_beta=lo, CI95_high_beta=hi, RR_multiplier_per_10_percentage_points=exp(b),
    RR_multiplier_CI95_low=exp(lo), RR_multiplier_CI95_high=exp(hi),
    Moderator_F=as.numeric(m$QM), Moderator_df1=1L, Moderator_df2=as.integer(m$k-m$p),
    Moderator_p_value=as.numeric(m$pval[2]), Residual_tau2=as.numeric(m$tau2),
    Residual_I2_percent=as.numeric(m$I2), Residual_QE=as.numeric(m$QE),
    Residual_QE_df=as.integer(m$k-m$p), Residual_QE_p_value=as.numeric(m$QEp),
    Pseudo_R2_percent=as.numeric(m$R2), Min_DA_percent=min(d$DA_exposure_percent),
    Max_DA_percent=max(d$DA_exposure_percent), stringsAsFactors=FALSE)
}
primary <- fit(dat)
primary_row <- summarize_fit(primary,dat,"Primary: reported cohort exposure")
alt <- dat
j <- which(alt$studlab=="Poletti et al., 2013")
stopifnot(length(j)==1L, abs(alt$DA_exposure_percent[j]-100*401/805)<1e-8)
alt$DA_exposure_percent[j] <- 100*409/805
alt_fit <- fit(alt)
results <- rbind(primary_row, summarize_fit(alt_fit,alt,"Sensitivity: Poletti subgroup sum"))
rows <- vector("list", nrow(dat))
for (i in seq_len(nrow(dat))) {
  sub <- dat[-i,,drop=FALSE]; warns <- character()
  m <- tryCatch(withCallingHandlers(fit(sub),warning=function(w) {
    warns <<- c(warns,conditionMessage(w)); invokeRestart("muffleWarning")
  }),error=function(e)e)
  if (inherits(m,"error")) {
    row <- primary_row; row[1,] <- NA
    row$Outcome <- "ICD"; row$Analysis <- "Leave-one-out influence diagnostic"
    row$Primary_studies <- nrow(counts); row$Studies <- nrow(sub)
    err <- conditionMessage(m)
  } else { row <- summarize_fit(m,sub,"Leave-one-out influence diagnostic"); err <- "" }
  row$Excluded_study <- dat$studlab[i]; row$Warning <- paste(warns,collapse=" | "); row$Error <- err
  rows[[i]] <- row
}
loo <- do.call(rbind,rows)
stopifnot(nrow(results)==2L, nrow(audit)==10L, nrow(loo)==8L, !anyDuplicated(loo$Excluded_study))
outputs <- list(ICD_Dopamine_Agonist_MetaRegression_Results.csv=results,
                ICD_Dopamine_Agonist_Studies_Audit.csv=audit,
                ICD_Dopamine_Agonist_Leave_One_Out.csv=loo)
for (nm in names(outputs)) {
  out <- file.path("Results",nm)
  write.csv(outputs[[nm]],out,row.names=FALSE,na="")
  stopifnot(file.exists(out), nrow(read.csv(out,check.names=FALSE))==nrow(outputs[[nm]]))
}
writeLines(c("Exploratory study-level dopamine agonist exposure meta-regression",
             "Primary model",capture.output(summary(primary)),"",
             "Sensitivity: Poletti subgroup sum",capture.output(summary(alt_fit)),"",
             capture.output(sessionInfo())),file.path("Results","ICD_Dopamine_Agonist_Model_Report.txt"))
if (any(nzchar(loo$Error))) warning("Inspect Error and Warning fields in the leave-one-out results.")
