
if (!requireNamespace("metafor", quietly = TRUE)) {
  stop('Package "metafor" is missing. Run install.packages("metafor") in the Console.')
}

input_counts <- "Anxiety_MetaAnalysis_v3.csv"
input_ages <- "Anxiety_Study_Ages_Source_Audit.csv"
if (!file.exists(input_counts) || !file.exists(input_ages)) {
  stop("Input files missing. Open RStudio in the extracted analysis folder and run this script again.")
}
dir.create("Results", showWarnings = FALSE)

counts <- read.csv(input_counts, check.names = FALSE, stringsAsFactors = FALSE)
names(counts) <- trimws(names(counts))
ages <- read.csv(input_ages, stringsAsFactors = FALSE, na.strings = c("", "NA"))

if (anyDuplicated(counts$studlab) || anyDuplicated(ages$Study)) {
  stop("Duplicated study names in the inputs.")
}
idx <- match(counts$studlab, ages$Study)
if (anyNA(idx)) stop("Missing age-source records for: ", paste(counts$studlab[is.na(idx)], collapse = ", "))

dat <- counts
source <- ages[idx, , drop = FALSE]
stopifnot(identical(as.character(dat$studlab), as.character(source$Study)))
for (nm in c("m.events", "m.n", "f.events", "f.n")) {
  dat[[nm]] <- suppressWarnings(as.numeric(dat[[nm]]))
}
if (anyNA(dat[c("m.events", "m.n", "f.events", "f.n")])) stop("Counts contain missing/non-numeric values.")
if (any(dat[["m.events"]] <= 0 | dat[["f.events"]] <= 0 |
        dat[["m.events"]] > dat[["m.n"]] | dat[["f.events"]] > dat[["f.n"]])) {
  stop("Unexpected zero events or invalid denominator; confirm continuity-correction policy.")
}

dat$Age_basis <- source$Age_basis
dat$Mean_age_years <- suppressWarnings(as.numeric(source$Published_cohort_mean_age_years))
dat$Source_cohort_N <- suppressWarnings(as.numeric(source$Published_cohort_N))

if (anyNA(dat$Source_cohort_N) ||
    any(dat$Source_cohort_N != dat[["m.n"]] + dat[["f.n"]])) {
  stop("Age-summary cohort size differs from cleaned anxiety dataset. Reconcile before analysis.")
}
if (any((dat$Age_basis == "reported_cohort_mean") != !is.na(dat$Mean_age_years))) {
  stop("Age_basis and recorded mean age disagree.")
}

dat <- metafor::escalc(measure = "RR",
  ai = dat[["m.events"]], bi = dat[["m.n"]] - dat[["m.events"]],
  ci = dat[["f.events"]], di = dat[["f.n"]] - dat[["f.events"]],
  data = dat)

dat$Source_page <- source$Source_PDF_page
dat$Source_PDF <- source$Source_PDF_filename
dat$Age_note <- source$Notes
included <- dat[!is.na(dat$Mean_age_years), , drop = FALSE]
excluded <- dat[is.na(dat$Mean_age_years), , drop = FALSE]
if (nrow(counts) != 14 || nrow(included) != 13) {
  stop("Unexpected study count. Investigate before interpreting the regression results.")
}

write.csv(included[, c("studlab", "Mean_age_years", "Age_basis", "yi", "vi", "Source_page", "Source_PDF", "Source_cohort_N", "Age_note")],
  "Results/Anxiety_Age_Studies_Included.csv", row.names = FALSE)
write.csv(excluded[, c("studlab", "Age_basis", "Age_note")],
  "Results/Anxiety_Age_Studies_Excluded.csv", row.names = FALSE)

fit_age <- function(d) {
  d$Age10 <- (d$Mean_age_years - 65) / 10
  metafor::rma(yi, vi, mods = ~ Age10, data = d,
               method = "REML", test = "knha")
}

primary <- fit_age(included)

loo <- do.call(rbind, lapply(seq_len(nrow(included)), function(i) {
  fit <- fit_age(included[-i, , drop = FALSE])
  data.frame(
    Omitted_study = included$studlab[i],
    Studies_remaining = as.integer(fit$k),
    RR_multiplier_per_10_years = exp(as.numeric(fit$b[2, 1])),
    CI95_low = exp(as.numeric(fit$ci.lb[2])),
    CI95_high = exp(as.numeric(fit$ci.ub[2])),
    Moderator_p_value = as.numeric(fit$pval[2])
  )
}))
write.csv(loo, "Results/Anxiety_Age_Leave_One_Out.csv", row.names = FALSE)

beta <- as.numeric(primary$b[2, 1])
ci_low <- as.numeric(primary$ci.lb[2])
ci_high <- as.numeric(primary$ci.ub[2])

results <- data.frame(
  Outcome = "Anxiety",
  Studies = as.integer(primary$k),
  Moderator = "Study mean age (per 10 years)",
  Model = "REML random-effects meta-regression",
  Inference = "Knapp-Hartung",
  Beta_log_RR_per_10_years = beta,
  CI95_low_log_RR = ci_low,
  CI95_high_log_RR = ci_high,
  RR_multiplier_per_10_years = exp(beta),
  RR_multiplier_CI95_low = exp(ci_low),
  RR_multiplier_CI95_high = exp(ci_high),
  Moderator_p_value = as.numeric(primary$pval[2]),
  Residual_tau2 = as.numeric(primary$tau2),
  Residual_I2_percent = as.numeric(primary$I2),
  Residual_QE = as.numeric(primary$QE),
  Residual_QE_df = as.integer(primary$k - primary$p),
  Residual_QE_p_value = as.numeric(primary$QEp),
  Pseudo_R2_percent = as.numeric(primary$R2)
)
write.csv(results, "Results/Anxiety_Age_MetaRegression_Results.csv", row.names = FALSE)

ages_grid <- seq(min(included$Mean_age_years), max(included$Mean_age_years), length.out = 200)
pred <- predict(primary, newmods = (ages_grid - 65) / 10)
weights <- 1 / (included$vi + as.numeric(primary$tau2))
pt_cex <- 0.9 + 1.8 * sqrt(weights / max(weights))

draw_bubble <- function() {
  op <- par(mar = c(5.6, 5.6, 1.3, 1.3), family = "sans", cex.axis = 1, cex.lab = 1)
  on.exit(par(op), add = TRUE)
  y_limits <- range(c(included$yi, as.numeric(pred$ci.lb), as.numeric(pred$ci.ub), 0))
  plot(included$Mean_age_years, included$yi, type = "n",
       xlab = "Mean age of study participants (years)",
       ylab = "Male-to-female anxiety RR (log scale)",
       yaxt = "n", ylim = y_limits)
  tick_rr <- c(0.25, 0.5, 0.75, 1, 1.5, 2)
  tick_rr <- tick_rr[log(tick_rr) >= y_limits[1] & log(tick_rr) <= y_limits[2]]
  axis(2, at = log(tick_rr), labels = tick_rr, las = 1)
  polygon(c(ages_grid, rev(ages_grid)), c(pred$ci.lb, rev(pred$ci.ub)),
          col = grDevices::adjustcolor("gray70", alpha.f = 0.45), border = NA)
  abline(h = 0, lty = 2, col = "gray45")
  lines(ages_grid, pred$pred, lwd = 2)
  points(included$Mean_age_years, included$yi, pch = 21,
         bg = "white", cex = pt_cex)
  legend("topright", legend = c("REML fitted effect", "95% CI of fitted mean", "RR = 1"),
         lty = c(1, NA, 2), lwd = c(2, NA, 1), pch = c(NA, 15, NA),
         pt.cex = c(NA, 2, NA), col = c("black", "gray70", "gray45"), bty = "n", cex = 0.80)
  mtext("Each point represents one study; bubble size reflects precision",
        side = 1, line = 4, cex = 0.74)
}

png("Results/Anxiety_Age_MetaRegression_Bubble.png",
    width = 9, height = 5.9, units = "in", res = 600, pointsize = 16, bg = "white")
draw_bubble()
dev.off()

pdf("Results/Anxiety_Age_MetaRegression_Bubble.pdf", width = 9, height = 5.9, pointsize = 16, family = "Helvetica")
draw_bubble()
dev.off()

report <- c(
  "", "MODEL", capture.output(summary(primary)),
  "", "LEAVE-ONE-OUT INFLUENCE CHECK", capture.output(print(loo, row.names = FALSE)),
  "", "RESULTS", capture.output(print(results, row.names = FALSE)),
  "", "SESSION", capture.output(sessionInfo())
)
writeLines(report, "Results/Anxiety_Age_MetaRegression_Full_Report.txt")

print(results, row.names = FALSE)
