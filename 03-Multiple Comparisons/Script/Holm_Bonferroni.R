outcomes <- c("Tremor", "Bradykinesia", "Dyskinesia", "Depression",
              "Anxiety", "ICD", "Fatigue", "Pain", "MoCA")
expected_studies <- c(11, 8, 11, 21, 14, 10, 11, 16, 10)
results <- read.csv("Data/All_Nine_Meta_Results.csv", stringsAsFactors = FALSE)
results$Outcome[results$Outcome == "Impulse control disorders"] <- "ICD"
stopifnot(nrow(results) == length(outcomes), !anyDuplicated(results$Outcome),
          setequal(results$Outcome, outcomes))
results <- results[match(outcomes, results$Outcome), , drop = FALSE]
stopifnot(identical(results$Outcome, outcomes), all(results$Studies == expected_studies))
rr <- results$Outcome != "MoCA"
stopifnot(all(results$Measure[rr] == "RR (male / female)"),
          all(results$Measure[!rr] == "MD (male - female; MoCA points)"))
cols <- c("Pooled_effect", "CI_95_lower", "CI_95_upper")
stopifnot(all(is.finite(as.matrix(results[cols]))),
          all(as.matrix(results[rr, cols]) > 0))
effect <- results$Pooled_effect
lower <- results$CI_95_lower
upper <- results$CI_95_upper
effect[rr] <- log(effect[rr])
lower[rr] <- log(lower[rr])
upper[rr] <- log(upper[rr])
stopifnot(all(upper > lower), all(abs(effect - (lower + upper) / 2) < 1e-10))
se <- (upper - lower) / (2 * qnorm(0.975))
results$P_value <- 2 * pnorm(-abs(effect / se))
stopifnot(all(is.finite(results$P_value)),
          all(results$P_value >= 0 & results$P_value <= 1))
results$Holm_adjusted_P <- p.adjust(results$P_value, method = "holm")
results$Significant_after_Holm <- results$Holm_adjusted_P < 0.05
results <- results[c("Outcome", "Studies", "Measure", "Pooled_effect",
                     "CI_95_lower", "CI_95_upper", "P_value",
                     "Holm_adjusted_P", "Significant_after_Holm")]
dir.create("Results", showWarnings = FALSE)
write.csv(results, "Results/Holm_Bonferroni_Results.csv", row.names = FALSE)
print(results[c("Outcome", "P_value", "Holm_adjusted_P", "Significant_after_Holm")],
      row.names = FALSE)
