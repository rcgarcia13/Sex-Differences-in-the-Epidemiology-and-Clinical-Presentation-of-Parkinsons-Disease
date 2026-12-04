outcome <- "Fatigue"
input_file <- "data.csv"
expected_k <- 11
if (!requireNamespace("meta", quietly = TRUE)) {
  stop('Install the meta package: install.packages("meta")')
}

dat <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE,
                fileEncoding = "UTF-8")
names(dat) <- tolower(trimws(names(dat)))
names(dat) <- gsub("[^a-z0-9]+", "_", names(dat))
names(dat) <- gsub("^_|_$", "", names(dat))
stopifnot(nrow(dat) == expected_k, "studlab" %in% names(dat),
          !anyNA(dat$studlab), all(nzchar(trimws(dat$studlab))),
          !anyDuplicated(dat$studlab))

required <- c("m_events", "m_n", "f_events", "f_n")
stopifnot(all(required %in% names(dat)))
for (nm in required) dat[[nm]] <- as.numeric(dat[[nm]])
stopifnot(all(is.finite(as.matrix(dat[required]))),
          all(as.matrix(dat[required]) == round(as.matrix(dat[required]))),
          all(dat$m_events > 0), all(dat$f_events > 0),
          all(dat$m_events <= dat$m_n), all(dat$f_events <= dat$f_n),
          all(1/dat$m_events - 1/dat$m_n + 1/dat$f_events - 1/dat$f_n > 0))
measure <- "RR (male / female)"
transform_effect <- exp
null_effect <- 1
fit_model <- function(d) {
  meta::metabin(event.e = d$m_events, n.e = d$m_n,
                event.c = d$f_events, n.c = d$f_n,
                studlab = d$studlab, sm = "RR", method = "Inverse",
                common = FALSE, random = TRUE, method.tau = "DL",
                method.random.ci = "classic", level.ma = 0.95)
}

summarize_fit <- function(fit, omitted) {
  stopifnot(all(is.finite(c(fit$TE.random, fit$lower.random,
                           fit$upper.random, fit$pval.random, fit$I2, fit$tau2))))
  data.frame(Outcome = outcome, Omitted_study = omitted,
             Studies = fit$k, Measure = measure,
             Pooled_effect = transform_effect(fit$TE.random),
             CI_95_lower = transform_effect(fit$lower.random),
             CI_95_upper = transform_effect(fit$upper.random),
             P_value = fit$pval.random, I2_percent = 100 * fit$I2,
             Tau2 = fit$tau2, stringsAsFactors = FALSE)
}

full <- summarize_fit(fit_model(dat), "None")
stopifnot(full$Studies == expected_k)
loo <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
  summarize_fit(fit_model(dat[-i, , drop = FALSE]), dat$studlab[i])
}))
stopifnot(nrow(loo) == expected_k, all(loo$Studies == expected_k - 1L))

loo$Significance_changed <- (loo$P_value < 0.05) != (full$P_value < 0.05)
loo$Direction_changed <- sign(loo$Pooled_effect - null_effect) !=
                         sign(full$Pooled_effect - null_effect)
loo$Absolute_effect_change <- abs(loo$Pooled_effect - full$Pooled_effect)
list_studies <- function(x) {
  if (length(x) == 0L) "None" else paste(x, collapse = "; ")
}
summary_table <- data.frame(
  Outcome = outcome, Measure = measure, Studies = full$Studies,
  Full_effect = full$Pooled_effect,
  Full_CI_95_lower = full$CI_95_lower, Full_CI_95_upper = full$CI_95_upper,
  Full_P_value = full$P_value, Full_I2_percent = full$I2_percent,
  LOO_effect_min = min(loo$Pooled_effect), LOO_effect_max = max(loo$Pooled_effect),
  LOO_P_min = min(loo$P_value), LOO_P_max = max(loo$P_value),
  LOO_I2_min = min(loo$I2_percent), LOO_I2_max = max(loo$I2_percent),
  LOO_significant = sum(loo$P_value < 0.05), LOO_iterations = nrow(loo),
  Omissions_changing_significance = list_studies(loo$Omitted_study[loo$Significance_changed]),
  Omissions_changing_direction = list_studies(loo$Omitted_study[loo$Direction_changed]),
  stringsAsFactors = FALSE)

dir.create("out", showWarnings = FALSE)
write.csv(full, file.path("out", "Fatigue_full.csv"), row.names = FALSE)
write.csv(loo, file.path("out", "Fatigue_loo.csv"), row.names = FALSE)
write.csv(summary_table, file.path("out", "Fatigue_sum.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path("out", "session.txt"))
