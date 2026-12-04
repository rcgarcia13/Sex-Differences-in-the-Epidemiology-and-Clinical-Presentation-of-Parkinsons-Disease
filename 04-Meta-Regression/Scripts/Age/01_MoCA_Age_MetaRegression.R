
if (!requireNamespace("metafor", quietly = TRUE)) {
  stop('Package "metafor" missing. Run install.packages("metafor") in the RStudio Console.')
}

input_scores <- "Cognitive_MetaAnalysis_v3.csv"
input_ages <- "MoCA_Study_Ages_Source_Audit.csv"
if (!file.exists(input_scores) || !file.exists(input_ages)) {
  stop("Input file(s) missing. Open the .Rproj file in this folder, then click Source.")
}
dir.create("Results", showWarnings = FALSE)

scores <- read.csv(input_scores, check.names = FALSE, stringsAsFactors = FALSE)
ages <- read.csv(input_ages, check.names = FALSE, stringsAsFactors = FALSE,
                 na.strings = c("", "NA"))
required <- c("studlab", "Mean_Male", "SD_Male", "N_Male",
              "Mean_Female", "SD_Female", "N_Female")
if (!all(required %in% names(scores))) stop("Unexpected column names in cleaned MoCA CSV.")
if (anyDuplicated(scores$studlab) || anyDuplicated(ages$Study)) {
  stop("Study names must be unique in both files.")
}
if (nrow(scores) != 10L || nrow(ages) != 10L) {
  stop("Expected exactly ten studies in both CSVs.")
}
idx <- match(scores$studlab, ages$Study)
if (anyNA(idx)) stop("Age audit missing studies: ",
                     paste(scores$studlab[is.na(idx)], collapse = ", "))
dat <- scores
src <- ages[idx, , drop = FALSE]
stopifnot(identical(as.character(dat$studlab), as.character(src$Study)))
for (nm in required[-1]) dat[[nm]] <- suppressWarnings(as.numeric(dat[[nm]]))
if (anyNA(dat[required[-1]])) stop("MoCA means, SDs, or Ns contain missing/non-numeric values.")
if (any(dat$N_Male < 2 | dat$N_Female < 2 |
        dat$SD_Male <= 0 | dat$SD_Female <= 0)) {
  stop("Invalid MoCA N or SD; investigate before fitting.")
}
if (any((dat$N_Male + dat$N_Female) != src$Source_cohort_N)) {
  stop("Source age cohort size does not match the cleaned MoCA analysis population.")
}

dat$Age_basis <- src$Age_basis
dat$Mean_age_years <- suppressWarnings(as.numeric(src$Reported_overall_mean_age_years))
dat$Source_page <- src$Source_PDF_page
dat$Source_PDF <- src$Source_PDF_filename
dat$Age_note <- src$Notes
is_derived <- dat$Age_basis == "calculated_from_sex_specific_means"
if (sum(is_derived) != 2L ||
    !setequal(as.character(dat$studlab[is_derived]), c("Boccalini et al., 2022", "Wu et al., 2020"))) {
  stop("Unexpected calculated-age studies (only Boccalini 2022 and Wu 2020 permitted).")
}
if (any(is.na(src$Male_age_N[is_derived]) |
        is.na(src$Female_age_N[is_derived]) |
        is.na(src$Male_mean_age_years[is_derived]) |
        is.na(src$Female_mean_age_years[is_derived]))) {
  stop("Missing required published age inputs for calculated cohort ages.")
}
if (any(src$Male_age_N[is_derived] != dat$N_Male[is_derived] |
        src$Female_age_N[is_derived] != dat$N_Female[is_derived])) {
  stop("Calculated age group Ns must match the cleaned MoCA population.")
}
dat$Mean_age_years[is_derived] <- (
  src$Male_mean_age_years[is_derived] * src$Male_age_N[is_derived] +
  src$Female_mean_age_years[is_derived] * src$Female_age_N[is_derived]
) / (src$Male_age_N[is_derived] + src$Female_age_N[is_derived])
if (anyNA(dat$Mean_age_years) ||
    any(dat$Mean_age_years < 18 | dat$Mean_age_years > 100)) {
  stop("Invalid/missing study-level mean age.")
}

dat <- metafor::escalc(measure = "MD",
  m1i = dat$Mean_Male, sd1i = dat$SD_Male, n1i = dat$N_Male,
  m2i = dat$Mean_Female, sd2i = dat$SD_Female, n2i = dat$N_Female,
  data = dat)
if (nrow(dat) != 10L || anyNA(dat$yi) || anyNA(dat$vi)) {
  stop("MoCA effect-size calculation failed.")
}
write.csv(dat[, c("studlab", "Mean_age_years", "Age_basis", "yi", "vi",
                   "N_Male", "N_Female", "Source_page", "Source_PDF", "Age_note")],
          "Results/MoCA_Age_Studies_Included.csv", row.names = FALSE)

fit_age <- function(d) {
  d$Age10 <- (d$Mean_age_years - 65) / 10
  metafor::rma(yi, vi, mods = ~ Age10, data = d,
               method = "REML", test = "knha")
}
primary <- fit_age(dat)

loo <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
  fit <- fit_age(dat[-i, , drop = FALSE])
  data.frame(
    Omitted_study = dat$studlab[i],
    Studies_remaining = as.integer(fit$k),
    MoCA_points_per_10_years = as.numeric(fit$b[2, 1]),
    CI95_low = as.numeric(fit$ci.lb[2]),
    CI95_high = as.numeric(fit$ci.ub[2]),
    Moderator_p_value = as.numeric(fit$pval[2])
  )
}))
write.csv(loo, "Results/MoCA_Age_Leave_One_Out.csv", row.names = FALSE)

results <- data.frame(
  Outcome = "MoCA",
  Studies = as.integer(primary$k),
  Moderator = "Study mean age (per 10 years)",
  Model = "REML random-effects meta-regression",
  Inference = "Knapp-Hartung",
  Beta_MoCA_points_per_10_years = as.numeric(primary$b[2, 1]),
  CI95_low_MoCA_points = as.numeric(primary$ci.lb[2]),
  CI95_high_MoCA_points = as.numeric(primary$ci.ub[2]),
  Moderator_p_value = as.numeric(primary$pval[2]),
  Residual_tau2 = as.numeric(primary$tau2),
  Residual_I2_percent = as.numeric(primary$I2),
  Residual_QE = as.numeric(primary$QE),
  Residual_QE_df = as.integer(primary$k - primary$p),
  Residual_QE_p_value = as.numeric(primary$QEp),
  Pseudo_R2_percent = as.numeric(primary$R2)
)
write.csv(results, "Results/MoCA_Age_MetaRegression_Results.csv", row.names = FALSE)

ages_grid <- seq(min(dat$Mean_age_years), max(dat$Mean_age_years), length.out = 200)
pred <- predict(primary, newmods = (ages_grid - 65) / 10)
weights <- 1 / (dat$vi + as.numeric(primary$tau2))
pt_cex <- 0.9 + 1.8 * sqrt(weights / max(weights))
draw_bubble <- function() {
  op <- par(mar = c(5.6, 5.6, 1.3, 1.3), family = "sans", cex.axis = 1, cex.lab = 1)
  on.exit(par(op), add = TRUE)
  y_limits <- range(c(dat$yi, as.numeric(pred$ci.lb), as.numeric(pred$ci.ub), 0))
  plot(dat$Mean_age_years, dat$yi, type = "n",
       xlab = "Mean age of study participants (years)",
       ylab = "Male minus female MoCA score (points)", ylim = y_limits)
  polygon(c(ages_grid, rev(ages_grid)), c(pred$ci.lb, rev(pred$ci.ub)),
          col = grDevices::adjustcolor("gray70", alpha.f = 0.45), border = NA)
  abline(h = 0, lty = 2, col = "gray45")
  lines(ages_grid, pred$pred, lwd = 2)
  points(dat$Mean_age_years, dat$yi, pch = 21, bg = "white", cex = pt_cex)
  legend("topright", legend = c("REML fitted effect", "95% CI of fitted mean", "MD = 0"),
         lty = c(1, NA, 2), lwd = c(2, NA, 1), pch = c(NA, 15, NA),
         pt.cex = c(NA, 2, NA), col = c("black", "gray70", "gray45"), bty = "n", cex = 0.80)
  mtext("Each point represents one study; bubble size reflects precision",
        side = 1, line = 4, cex = 0.74)
}
png("Results/MoCA_Age_MetaRegression_Bubble.png", width = 9, height = 5.9, units = "in", res = 600, pointsize = 16, bg = "white")
draw_bubble()
dev.off()
pdf("Results/MoCA_Age_MetaRegression_Bubble.pdf", width = 9, height = 5.9, pointsize = 16, family = "Helvetica")
draw_bubble()
dev.off()

report <- c(
  "", "MODEL", capture.output(summary(primary)),
  "", "LEAVE-ONE-OUT", capture.output(print(loo, row.names = FALSE)),
  "", "SUMMARY", capture.output(print(results, row.names = FALSE)),
  "", "SESSION", capture.output(sessionInfo())
)
writeLines(report, "Results/MoCA_Age_MetaRegression_Full_Report.txt")
print(results, row.names = FALSE)
