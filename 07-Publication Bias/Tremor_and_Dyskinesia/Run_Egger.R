outcomes <- c("Tremor", "Dyskinesia")
dir.create("Results", showWarnings = FALSE)

for (outcome in outcomes) {
  d <- read.csv(file.path("Data", paste0(outcome, ".csv")), stringsAsFactors = FALSE)
  stopifnot(nrow(d) == 11, all(d$Male_events > 0), all(d$Female_events > 0),
            all(d$Male_events <= d$Male_N), all(d$Female_events <= d$Female_N))
  yi <- log((d$Male_events / d$Male_N) / (d$Female_events / d$Female_N))
  vi <- 1/d$Male_events - 1/d$Male_N + 1/d$Female_events - 1/d$Female_N
  sei <- sqrt(vi)
  stopifnot(all(is.finite(sei)), all(sei > 0))
  fit <- lm(I(yi/sei) ~ I(1/sei))
  co <- summary(fit)$coefficients[1, ]
  ci <- confint(fit)[1, ]
  w <- 1/vi
  fixed <- sum(w * yi)/sum(w)
  q <- sum(w * (yi - fixed)^2)
  tau2 <- max(0, (q - (length(yi) - 1))/(sum(w) - sum(w^2)/sum(w)))
  wr <- 1/(vi + tau2)
  pooled <- sum(wr * yi)/sum(wr)
  result <- data.frame(Outcome = outcome, Studies = length(yi),
                       Egger_intercept = unname(co[1]), CI_lower = unname(ci[1]),
                       CI_upper = unname(ci[2]), t = unname(co[3]),
                       df = df.residual(fit), p = unname(co[4]), Pooled_RR = exp(pooled))
  write.csv(result, file.path("Results", paste0(outcome, "_Egger_Results.csv")), row.names = FALSE)
  print(result, row.names = FALSE)
  draw_funnel <- function() {
    par(family = "serif", mar = c(5.2, 5.5, 3.7, 1.1),
        xaxs = "i", yaxs = "i", cex = 1, xpd = FALSE)
    plot(yi, sei, type = "n", xlim = log(c(.18, 2.5)), ylim = c(.5, 0),
         axes = FALSE, ann = FALSE)
    ticks <- c(.2, .3, .5, .75, 1, 1.5, 2)
    axis(1, at = log(ticks), labels = sprintf("%.2f", ticks), cex.axis = 1.1, tck = -.035, mgp = c(3, 1.4, 0))
    axis(2, at = seq(0, .5, .1), labels = sprintf("%.1f", seq(0, .5, .1)),
         las = 1, cex.axis = 1.1, tck = -.025, mgp = c(3, 1.4, 0))
    s <- seq(0, .5, length.out = 201)
    lines(pooled - 1.96*s, s, lty = 2, lwd = 1)
    lines(pooled + 1.96*s, s, lty = 2, lwd = 1)
    abline(v = pooled, lwd = 1.2)
    abline(v = 0, lty = 3, col = "gray45")
    points(yi, sei, pch = 16, cex = 1.2)
    mtext(outcome, side = 3, line = 2.2, font = 2, cex = 1.12)
    mtext(sprintf("k = %d; Egger P = %.3f", nrow(d), co[4]), side = 3, line = 0.6, cex = 1)
    mtext("Male-to-female RR (log scale)", side = 1, line = 3.7, cex = 1.1)
    mtext("Standard error of log(RR)", side = 2, line = 3.9, cex = 1.1)
  }
  png(file.path("Results", paste0(outcome, "_Funnel_Plot.png")), width = 7,
      height = 6, units = "in", res = 600, bg = "white", pointsize = 16)
  draw_funnel()
  dev.off()
}
