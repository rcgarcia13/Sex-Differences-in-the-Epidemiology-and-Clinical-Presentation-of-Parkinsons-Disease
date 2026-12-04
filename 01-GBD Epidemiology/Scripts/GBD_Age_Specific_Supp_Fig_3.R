gbd <- read.csv("Age_Specific_PR_IR.csv", stringsAsFactors = FALSE)

age_groups <- c(paste0(seq(40, 90, 5), "-", seq(44, 94, 5), " years"),
                "95+ years")

d <- subset(gbd, location_name == "Global" & year == 2023 &
              cause_name == "Parkinson's disease" & metric_name == "Rate" &
              population_group_name == "All Population" &
              measure_name %in% c("Incidence", "Prevalence") &
              sex_name %in% c("Male", "Female") & age_name %in% age_groups)

stopifnot(nrow(d) == 48L,
          !anyDuplicated(d[c("measure_name", "age_name", "sex_name")]),
          all(is.finite(d$val)), all(d$val > 0))

rates <- reshape(d[c("measure_name", "age_name", "sex_name", "val")],
                 idvar = c("measure_name", "age_name"),
                 timevar = "sex_name", direction = "wide")
rates$ratio <- rates$val.Male / rates$val.Female

incidence <- subset(rates, measure_name == "Incidence")
prevalence <- subset(rates, measure_name == "Prevalence")
incidence <- incidence[match(age_groups, incidence$age_name), ]
prevalence <- prevalence[match(age_groups, prevalence$age_name), ]

x <- seq_along(age_groups)
labels <- sub(" years$", "", age_groups)
colors <- c("#1F77B4", "#FF7F0E")

plot_figure <- function() {
  par(mar = c(4.5, 4.5, 0.7, 0.6), mgp = c(2.6, 0.65, 0),
      family = "serif", las = 1, bty = "l", xaxs = "i", yaxs = "i")

  plot(x, incidence$ratio, type = "n", xaxt = "n", yaxt = "n",
       xlim = c(0.45, 12.55), ylim = c(0.98, 1.92),
       xlab = "", ylab = "Male-to-female rate ratio", las = 0)

  axis(1, at = x, labels = FALSE, tck = -0.018)
  axis(2, at = seq(1, 1.9, 0.15),
       labels = sprintf("%.2f", seq(1, 1.9, 0.15)), las = 1, tck = -0.018)
  text(x, par("usr")[3] - 0.035, labels = labels,
       srt = 45, adj = 1, xpd = TRUE, cex = 0.9)
  mtext("Age group (years)", side = 1, line = 3.5)

  abline(h = 1, col = "gray50", lty = 3, lwd = 1)
  lines(x, incidence$ratio, type = "o", col = colors[1],
        pch = 16, lty = 1, lwd = 2, cex = 0.85)
  lines(x, prevalence$ratio, type = "o", col = colors[2],
        pch = 15, lty = 2, lwd = 2, cex = 0.85)

  legend("topleft", legend = c("Incidence", "Prevalence"),
         col = colors, lty = c(1, 2), pch = c(16, 15),
         lwd = 2, pt.cex = 0.85, horiz = TRUE, bty = "n",
         inset = c(0.015, 0.01), seg.len = 2.4)
}

pdf("Supplementary_Figure_7_GBD_Age_Specific.pdf", width = 7.1,
    height = 3.8, family = "Times", useDingbats = FALSE)
plot_figure()
dev.off()

png("Supplementary_Figure_7_GBD_Age_Specific.png", width = 7.1,
    height = 3.8, units = "in", res = 600)
plot_figure()
dev.off()

if (interactive()) plot_figure()
