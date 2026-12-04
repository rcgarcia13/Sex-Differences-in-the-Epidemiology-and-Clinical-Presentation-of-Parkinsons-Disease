input_file <- "Bradykinesia_MetaAnalysis_v3.csv"
outcome <- "Bradykinesia"
output_stub <- "Bradykinesia"

if (!requireNamespace("meta", quietly = TRUE)) {
  stop('Install the R package meta first: install.packages("meta")')
}

if (!file.exists(input_file)) {
  stop("Cannot find: ", input_file, "\nOpen the included .Rproj or set the working directory to the extracted package folder.")
}
dat <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE,
                fileEncoding = "UTF-8")
names(dat) <- tolower(trimws(names(dat)))
names(dat) <- gsub("[^a-z0-9]+", "_", names(dat))
names(dat) <- gsub("^_|_$", "", names(dat))
if (!"studlab" %in% names(dat)) stop("Missing 'studlab' study-label column.")
if (anyNA(dat$studlab) || any(trimws(dat$studlab) == "") ||
    anyDuplicated(dat$studlab)) stop("Missing or duplicate study labels.")

needed <- c("m_events", "m_n", "f_events", "f_n")
missing <- setdiff(needed, names(dat))
if (length(missing)) stop("Missing required columns: ", paste(missing, collapse = ", "))
for (nm in needed) {
  dat[[nm]] <- suppressWarnings(as.numeric(dat[[nm]]))
}
if (any(!is.finite(as.matrix(dat[needed])))) stop("Missing or non-numeric event/sample-size entry.")
if (any(dat$m_n < 1 | dat$f_n < 1 | dat$m_events < 0 | dat$f_events < 0 |
        dat$m_events > dat$m_n | dat$f_events > dat$f_n)) {
  stop("Invalid sample size or event count. Inspect the input CSV.")
}
if (any(vapply(dat[needed], function(z) any(z != round(z)), logical(1)))) {
  stop("Event counts and sample sizes must be whole numbers.")
}
if (any(dat$m_events == 0 | dat$f_events == 0)) {
  stop("A zero-event group was detected. A continuity-correction decision is needed before running.")
}
if (nrow(dat) < 3) stop("Too few studies for the requested prediction interval.")

fit <- meta::metabin(
  event.e = dat$m_events, n.e = dat$m_n,
  event.c = dat$f_events, n.c = dat$f_n,
  studlab = dat$studlab,
  sm = "RR", method = "Inverse",
  common = FALSE, random = TRUE,
  method.tau = "DL", method.random.ci = "classic",
  prediction = TRUE, method.predict = "V",
  level.ma = 0.95, level.predict = 0.95
)

results <- data.frame(
  Outcome = outcome,
  Studies = fit$k,
  Male_N = sum(dat$m_n), Female_N = sum(dat$f_n),
  Measure = "RR (male / female)",
  Pooled_effect = exp(fit$TE.random),
  CI_95_lower = exp(fit$lower.random),
  CI_95_upper = exp(fit$upper.random),
  PI_95_lower = exp(fit$lower.predict),
  PI_95_upper = exp(fit$upper.predict),
  I2_percent = 100 * fit$I2,
  Tau2 = fit$tau2,
  Q = fit$Q,
  stringsAsFactors = FALSE
)

output_dir <- "Results"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
results_file <- file.path(output_dir, paste0(output_stub, "_Results.csv"))
notes_file <- file.path(output_dir, paste0(output_stub, "_Results.txt"))
write.csv(results, results_file, row.names = FALSE, na = "")

report <- c(
  paste("Outcome:", outcome),
  paste("Number of studies:", results$Studies),
  paste("Effect:", results$Measure),
  sprintf("Pooled effect: %.6f", results$Pooled_effect),
  sprintf("95%% confidence interval: [%.6f, %.6f]", results$CI_95_lower, results$CI_95_upper),
  sprintf("95%% prediction interval: [%.6f, %.6f]", results$PI_95_lower, results$PI_95_upper),
  sprintf("I-squared (%%): %.4f", results$I2_percent),
  sprintf("Tau-squared: %.8f", results$Tau2),
  "Model: inverse-variance random effects; DerSimonian-Laird tau-squared",
  "Pooled CI: classic normal; PI: Veroniki with t distribution (k-1 df)",
  paste("R version:", as.character(getRversion())),
  paste("meta package version:", as.character(utils::packageVersion("meta"))),
  "Original input CSV was not modified."
)
writeLines(report, notes_file, useBytes = TRUE)

source("Forest_Plot.R", local = TRUE)
save_forest(fit, output_dir, output_stub)
