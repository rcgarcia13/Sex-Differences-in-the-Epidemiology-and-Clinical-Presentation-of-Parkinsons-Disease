
outcome <- "Depression"
input_file <- "data.csv"
expected_k <- 21
if (!requireNamespace("meta", quietly = TRUE)) {
  stop('Install meta: install.packages("meta")')
}

dat <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE,
                fileEncoding = "UTF-8")
names(dat) <- tolower(trimws(names(dat)))
names(dat) <- gsub("[^a-z0-9]+", "_", names(dat))
names(dat) <- gsub("^_|_$", "", names(dat))
required <- c("studlab", "m_events", "m_n", "f_events", "f_n")
stopifnot(all(required %in% names(dat)), nrow(dat) == expected_k,
          nrow(dat) > 10L, !anyNA(dat$studlab),
          all(nzchar(trimws(dat$studlab))), !anyDuplicated(dat$studlab))
counts <- required[-1L]
for (nm in counts) dat[[nm]] <- as.numeric(dat[[nm]])
stopifnot(all(is.finite(as.matrix(dat[counts]))),
          all(as.matrix(dat[counts]) == round(as.matrix(dat[counts]))),
          all(dat$m_events > 0), all(dat$f_events > 0),
          all(dat$m_n >= dat$m_events), all(dat$f_n >= dat$f_events))

fit <- meta::metabin(event.e = dat$m_events, n.e = dat$m_n,
                     event.c = dat$f_events, n.c = dat$f_n,
                     studlab = dat$studlab, sm = "RR", method = "Inverse",
                     common = FALSE, random = TRUE, method.tau = "DL",
                     method.random.ci = "classic", level.ma = 0.95)
log_rr <- as.numeric(fit$TE)
se <- as.numeric(fit$seTE)
stopifnot(fit$k == expected_k, length(log_rr) == expected_k,
          all(is.finite(log_rr)), all(is.finite(se)), all(se > 0))
stopifnot(isTRUE(all.equal(log_rr, log((dat$m_events / dat$m_n) /
                                     (dat$f_events / dat$f_n)), tolerance = 1e-8)),
          isTRUE(all.equal(se^2, 1/dat$m_events - 1/dat$m_n +
                           1/dat$f_events - 1/dat$f_n, tolerance = 1e-8)))

precision <- 1 / se
standardized_effect <- log_rr / se
egger <- lm(standardized_effect ~ precision)
co <- coef(summary(egger))["(Intercept)", ]
ci <- confint(egger, "(Intercept)", level = 0.95)
results <- data.frame(
  Outcome = outcome, Studies = fit$k,
  Egger_intercept = unname(co[1]), SE = unname(co[2]),
  CI_95_lower = unname(ci[1, 1]), CI_95_upper = unname(ci[1, 2]),
  t_statistic = unname(co[3]), df = df.residual(egger),
  P_value = unname(co[4]), Pooled_RR = exp(fit$TE.random),
  Pooled_RR_CI_lower = exp(fit$lower.random),
  Pooled_RR_CI_upper = exp(fit$upper.random),
  Tau2 = fit$tau2, I2_percent = 100 * fit$I2
)
study_effects <- data.frame(Study = dat$studlab, log_RR = log_rr,
                            SE_log_RR = se, RR = exp(log_rr),
                            Precision = precision,
                            Standardized_effect = standardized_effect)

dir.create("out", showWarnings = FALSE)
write.csv(results, file.path("out", paste0(outcome, "_Egger.csv")),
          row.names = FALSE)
write.csv(study_effects, file.path("out", paste0(outcome, "_Effects.csv")),
          row.names = FALSE)

draw_funnel <- function() {
  center <- fit$TE.random
  ymax <- max(0.5, 1.1 * max(se))
  ticks <- c(0.2, 0.3, 0.5, 0.75, 1, 1.5, 2)
  xlim <- range(log(c(0.18, 2.5)), log_rr,
                center + c(-1, 1) * 1.96 * ymax)
  par(mar = c(4.8, 4.8, 4.2, 1.0), family = "serif", las = 1,
      mgp = c(3.1, 0.9, 0), cex = 1, cex.axis = 1, cex.lab = 1,
      xaxs = "i", yaxs = "i", lwd = 1.2)
  plot(log_rr, se, type = "n", xlim = xlim, ylim = c(ymax, 0),
       xaxt = "n", xlab = "Male-to-female RR (log scale)",
       ylab = "Standard error of log(RR)", bty = "l")
  axis(1, at = log(ticks), labels = format(ticks, trim = TRUE))
  lines(c(center, center - 1.96 * ymax), c(0, ymax), lty = 2, lwd = 1.5)
  lines(c(center, center + 1.96 * ymax), c(0, ymax), lty = 2, lwd = 1.5)
  abline(v = center, lwd = 1.6)
  abline(v = 0, lty = 3, col = "grey45", lwd = 1.2)
  points(log_rr, se, pch = 21, bg = "black", col = "black", cex = 1)
  title(main = outcome, line = 2.4, cex.main = 1.1)
  mtext(sprintf("k = %d; Egger P = %.3f", fit$k, results$P_value),
        side = 3, line = 0.6, cex = 0.9)
}
pdf(file.path("out", paste0(outcome, "_Funnel.pdf")),
    width = 7, height = 6, pointsize = 18, family = "serif", useDingbats = FALSE)
draw_funnel()
dev.off()
png(file.path("out", paste0(outcome, "_Funnel.png")),
    width = 7, height = 6, units = "in", res = 600, pointsize = 18, bg = "white")
draw_funnel()
dev.off()
writeLines(capture.output(sessionInfo()), file.path("out", "Session.txt"))
