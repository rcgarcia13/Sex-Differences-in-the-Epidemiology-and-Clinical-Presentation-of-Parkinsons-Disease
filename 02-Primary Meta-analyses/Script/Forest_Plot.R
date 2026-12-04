# Shared forest-plot export settings for all nine primary outcomes.
# Requires meta 9.0-0 or later; autosizing prevents fixed-device clipping.
# PNG is for manuscript insertion; PDF preserves vector artwork.
save_forest <- function(fit, output_dir, output_stub) {
  if (utils::packageVersion("meta") < "9.0.0") {
    stop("Install meta version 9.0-0 or later for the standardized forest plots.")
  }
  continuous <- identical(fit$sm, "MD")
  left <- if (continuous) {
    c("studlab", "n.e", "mean.e", "sd.e", "n.c", "mean.c", "sd.c")
  } else {
    c("studlab", "event.e", "n.e", "event.c", "n.c")
  }
  left_labels <- if (continuous) {
    c("Study", "N", "Mean", "SD", "N", "Mean", "SD")
  } else {
    c("Study", "Events", "N", "Events", "N")
  }
  axis_label <- if (continuous) "Mean difference (male - female)" else "Risk ratio (male / female)"
  for (ext in c("pdf", "png")) {
    filename <- paste0(output_stub, "_Forest_With_PI.", ext)
    tryCatch({
      meta::forest(
        fit, layout = "meta", common = FALSE, random = TRUE,
        prediction = TRUE, weight.study = "random",
        leftcols = left, leftlabs = left_labels,
        rightcols = c("effect.ci", "w.random"),
        rightlabs = c(paste0(fit$sm, " [95% CI]"), "Weight"),
        label = list(e = "Male", c = "Female", left = "", right = ""),
        smlab = "", xlab = axis_label,
        fontfamily = "sans", fontsize = 18,
        fs = list(heading = 18, study = 18, study.labels = 18,
                  random = 18, random.labels = 18, predict = 18,
                  predict.labels = 18, hetstat = 18, test.overall = 18,
                  axis = 17, xlab = 18, smlab = 18, details = 17),
        ff = list(heading = "bold", random = "bold", random.labels = "bold"),
        type = list(study = "square", random = "diamond"),
        col = list(study = "black", study.text = "black", square = "black",
                   square.lines = "black", diamond.random = "black",
                   diamond.lines.random = "black", predict = "white",
                   predict.lines = "black", lines = "black", label = "black"),
        print = list(I2 = TRUE, tau2 = TRUE),
        header.line = "below", spacing = 1.15, plotwidth = "6cm",
        lwd = 1.4, details = FALSE,
        filename = filename, path = output_dir, device = ext,
        device.args = list(bg = "white"), units = "in",
        width = max(11, .width * 1.04), height = .height * 1.04,
        dpi = 600, dev.off = TRUE
      )
      target <- file.path(output_dir, filename)
      if (!file.exists(target) || file.info(target)$size <= 0) {
        stop("Plot file was not created: ", target)
      }
    }, error = function(e) {
      warning("The statistics CSV was saved, but the ", ext,
              " forest plot failed: ", conditionMessage(e))
    })
  }
}
