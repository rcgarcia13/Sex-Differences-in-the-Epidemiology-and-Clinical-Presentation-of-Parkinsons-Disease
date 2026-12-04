
if (!requireNamespace("metafor", quietly = TRUE)) {
  stop('Package "metafor" is missing. Run install.packages("metafor") in the Console.')
}

input_counts <- "Pain_MetaAnalysis_v3.csv"
input_ages <- "Pain_Study_Ages_Source_Audit.csv"
if (!file.exists(input_counts) || !file.exists(input_ages)) {
  stop("Input files missing. Open the included RStudio project to set the working directory.")
}
dir.create("Results", showWarnings = FALSE)

counts <- read.csv(input_counts, check.names = FALSE, stringsAsFactors = FALSE)
names(counts) <- trimws(names(counts))
ages <- read.csv(input_ages, check.names = FALSE, stringsAsFactors = FALSE,
                 na.strings = c("", "NA"))
required <- c("studlab", "m.events", "m.n", "f.events", "f.n")
if (!all(required %in% names(counts))) stop("Cleaned pain CSV has unexpected column names.")
if (anyDuplicated(counts$studlab) || anyDuplicated(ages$Study)) {
  stop("Study identifiers must be unique in both files.")
}
idx <- match(counts$studlab, ages$Study)
if (anyNA(idx)) stop("Missing age-source records for: ",
                    paste(counts$studlab[is.na(idx)], collapse = ", "))

dat <- counts
src <- ages[idx, , drop = FALSE]
stopifnot(identical(as.character(dat$studlab), as.character(src$Study)))
for (nm in c("m.events", "m.n", "f.events", "f.n")) {
  dat[[nm]] <- suppressWarnings(as.numeric(dat[[nm]]))
}
if (anyNA(dat[c("m.events", "m.n", "f.events", "f.n")])) {
  stop("Event counts/denominators contain missing or non-numeric values.")
}
if (any(dat[["m.events"]] <= 0 | dat[["f.events"]] <= 0 |
        dat[["m.events"]] > dat[["m.n"]] |
        dat[["f.events"]] > dat[["f.n"]])) {
  stop("Zero events or invalid denominators; review continuity-correction policy.")
}

dat$Age_basis <- src$Age_basis
dat$Mean_age_years <- suppressWarnings(as.numeric(src$Published_cohort_mean_age_years))
dat$Source_cohort_N <- suppressWarnings(as.numeric(src$Published_cohort_N))
dat$Age_note <- src$Notes
dat$Source_page <- src$Source_PDF_page
dat$Source_PDF <- src$Source_PDF_filename

is_derived <- dat$Age_basis == "calculated_from_complete_pain_groups"
if (sum(is_derived) != 1L ||
    !identical(as.character(dat$studlab[is_derived]), "Li et al., 2022")) {
  stop("Expected Li 2022 as the one study with derived mean age.")
}
if (any(is.na(src$Pain_group_N[is_derived]) |
        is.na(src$No_pain_group_N[is_derived]) |
        is.na(src$Pain_group_mean_age_years[is_derived]) |
        is.na(src$No_pain_group_mean_age_years[is_derived]))) {
  stop("Required published pain/no-pain age summaries are missing for Li 2022.")
}
if (any(src$Pain_group_N[is_derived] + src$No_pain_group_N[is_derived] !=
        dat[["m.n"]][is_derived] + dat[["f.n"]][is_derived])) {
  stop("Li 2022 pain-defined group sample sizes do not cover the meta-analysis population.")
}
dat$Mean_age_years[is_derived] <- (
  src$Pain_group_mean_age_years[is_derived] * src$Pain_group_N[is_derived] +
  src$No_pain_group_mean_age_years[is_derived] * src$No_pain_group_N[is_derived]
) / (src$Pain_group_N[is_derived] + src$No_pain_group_N[is_derived])

cohort_N <- dat[["m.n"]] + dat[["f.n"]]
size_mismatch <- dat$Source_cohort_N != cohort_N
permitted <- dat$studlab == "Martinez-Martin et al., 2012" &
  dat$Age_basis == "reported_mean_one_patient_cohort_discrepancy" &
  dat$Source_cohort_N == 951 & cohort_N == 950
if (anyNA(dat$Source_cohort_N) || any(size_mismatch & !permitted)) {
  stop("Unresolved cohort-size discrepancy: ",
       paste(dat$studlab[which(size_mismatch & !permitted)], collapse = ", "))
}
if (sum(permitted) != 1L) stop("Unexpected Martinez-Martin cohort documentation.")
if (any(is.na(dat$Mean_age_years) & dat$Age_basis != "median_only")) {
  stop("Missing age in a study not designated median-only.")
}

dat <- metafor::escalc(measure = "RR",
  ai = dat[["m.events"]], bi = dat[["m.n"]] - dat[["m.events"]],
  ci = dat[["f.events"]], di = dat[["f.n"]] - dat[["f.events"]], data = dat)

included <- dat[!is.na(dat$Mean_age_years), , drop = FALSE]
excluded <- dat[is.na(dat$Mean_age_years), , drop = FALSE]
if (nrow(counts) != 16L || nrow(included) != 15L || nrow(excluded) != 1L ||
    !identical(as.character(excluded$studlab), "Alis et al., 2025")) {
  stop("Unexpected number or identity of included pain studies.")
}
write.csv(included[, c("studlab", "Mean_age_years", "Age_basis", "yi", "vi",
                        "Source_cohort_N", "Source_page", "Source_PDF", "Age_note")],
          "Results/Pain_Age_Studies_Included.csv", row.names = FALSE)
write.csv(excluded[, c("studlab", "Age_basis", "Age_note")],
          "Results/Pain_Age_Studies_Excluded.csv", row.names = FALSE)

fit_age <- function(d) {
  d$Age10 <- (d$Mean_age_years - 65) / 10
  metafor::rma(yi, vi, mods = ~ Age10, data = d, method = "REML", test = "knha")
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
write.csv(loo, "Results/Pain_Age_Leave_One_Out.csv", row.names = FALSE)

beta <- as.numeric(primary$b[2, 1])
ci_low <- as.numeric(primary$ci.lb[2])
ci_high <- as.numeric(primary$ci.ub[2])
results <- data.frame(
  Outcome = "Pain",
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
write.csv(results, "Results/Pain_Age_MetaRegression_Results.csv", row.names = FALSE)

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
       ylab = "Male-to-female pain RR (log scale)",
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
png("Results/Pain_Age_MetaRegression_Bubble.png", width = 9, height = 5.9, units = "in", res = 600, pointsize = 16, bg = "white")
draw_bubble()
dev.off()
pdf("Results/Pain_Age_MetaRegression_Bubble.pdf", width = 9, height = 5.9, pointsize = 16, family = "Helvetica")
draw_bubble()
dev.off()

report <- c(
  "", "MODEL", capture.output(summary(primary)),
  "", "LEAVE-ONE-OUT", capture.output(print(loo, row.names = FALSE)),
  "", "RESULTS", capture.output(print(results, row.names = FALSE)),
  "", "SESSION", capture.output(sessionInfo())
)
writeLines(report, "Results/Pain_Age_MetaRegression_Full_Report.txt")
print(results, row.names = FALSE)
