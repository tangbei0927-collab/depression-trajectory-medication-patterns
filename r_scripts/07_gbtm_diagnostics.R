# ============================================================================
# 07_gbtm_diagnostics.R
# Purpose: Comprehensive trajectory model diagnostics comparing 2-7 groups
#          with linear, quadratic, and cubic polynomials. Generates Table S1
#          with AIC, BIC, ABIC, AvePP, OCC, and entropy for all models.
# Outputs: tableS1_gbtm_model_diagnostics.csv, plot_bic_comparison.png,
#          plot_avepp_comparison.png
# ============================================================================

library(lcmm)
library(dplyr)
library(ggplot2)
library(readr)

# ----------------------------------------------------------------------------
# 1. Load data
# ----------------------------------------------------------------------------
data <- read_csv("data/analytic_sample.csv")

data_long <- data %>%
  filter(!is.na(PHQ_9), !is.na(visit_order), !is.na(ID)) %>%
  group_by(ID) %>%
  mutate(NormTime = (visit_order - min(visit_order)) /
                      (max(visit_order) - min(visit_order))) %>%
  ungroup()

# ----------------------------------------------------------------------------
# 2. Function to compute diagnostic metrics
# ----------------------------------------------------------------------------
compute_diagnostics <- function(model, ng) {
  bic <- model$BIC
  aic <- model$AIC
  n <- model$ns
  npar <- length(model$best)
  abic <- bic - log(n) * (npar - 1)

  pp <- model$pprob[, paste0("prob", 1:ng), drop = FALSE]
  pp_log <- pp * log(pp)
  pp_log[is.na(pp_log)] <- 0
  entropy <- 1 + sum(pp_log) / (n * log(ng))
  rel_entropy <- entropy / log(ng)

  assigned <- model$pprob$class
  avepp <- mean(sapply(1:nrow(pp), function(i) pp[i, assigned[i]]))

  occ_values <- sapply(1:nrow(pp), function(i) {
    p_max <- pp[i, assigned[i]]
    p_sum_others <- sum(pp[i, ]) - p_max
    if (p_sum_others == 0) return(Inf)
    return(p_max / p_sum_others)
  })
  occ <- mean(occ_values[is.finite(occ_values)])
  conv <- ifelse(!is.null(model$conv), model$conv, NA)

  data.frame(
    Groups = ng,
    Degree = NA,
    BIC = bic,
    AIC = aic,
    ABIC = abic,
    Entropy = entropy,
    RelativeEntropy = rel_entropy,
    AvePP = avepp,
    OCC = occ,
    Conv = conv,
    stringsAsFactors = FALSE
  )
}

# ----------------------------------------------------------------------------
# 3. Fit models for 2-7 groups, degrees 1-3
# ----------------------------------------------------------------------------
model_results <- data.frame(
  Groups = integer(),
  Degree = integer(),
  BIC = numeric(),
  AIC = numeric(),
  ABIC = numeric(),
  Entropy = numeric(),
  RelativeEntropy = numeric(),
  AvePP = numeric(),
  OCC = numeric(),
  Conv = numeric(),
  stringsAsFactors = FALSE
)

fitted_models <- list()

for (k in 2:7) {
  for (deg in 1:3) {
    cat("Fitting model: k =", k, ", degree =", deg, "\n")

    if (deg == 1) {
      fixed_f <- PHQ_9 ~ NormTime
      mixture_f <- ~ NormTime
    } else if (deg == 2) {
      fixed_f <- PHQ_9 ~ NormTime + I(NormTime^2)
      mixture_f <- ~ NormTime + I(NormTime^2)
    } else {
      fixed_f <- PHQ_9 ~ NormTime + I(NormTime^2) + I(NormTime^3)
      mixture_f <- ~ NormTime + I(NormTime^2) + I(NormTime^3)
    }

    single_model <- try(
      hlme(fixed = fixed_f, random = ~ -1, subject = "ID", ng = 1,
           data = data_long, maxiter = 500),
      silent = TRUE
    )

    if (inherits(single_model, "try-error") || is.null(single_model)) {
      cat("  Single-group model failed for k=", k, "deg=", deg, "\n")
      next
    }

    multi_model <- try(
      hlme(fixed = fixed_f, mixture = mixture_f, random = ~ -1,
           subject = "ID", ng = k, data = data_long,
           B = single_model, maxiter = 2000,
           convB = 1e-4, convL = 1e-4, convG = 1e-4),
      silent = TRUE
    )

    if (inherits(multi_model, "try-error") || is.null(multi_model)) {
      cat("  Multi-group model failed for k=", k, "deg=", deg, "\n")
      next
    }

    if (is.null(multi_model$BIC) || length(multi_model$BIC) == 0 ||
        is.null(multi_model$pprob)) {
      cat("  Model did not converge for k=", k, "deg=", deg, "\n")
      next
    }

    diag_df <- compute_diagnostics(multi_model, k)
    diag_df$Degree <- deg
    model_results <- rbind(model_results, diag_df)
    fitted_models[[paste0("k", k, "_deg", deg)]] <- multi_model

    cat("  Success: BIC =", round(diag_df$BIC, 2),
        ", AvePP =", round(diag_df$AvePP, 3),
        ", OCC =", round(diag_df$OCC, 3), "\n")
  }
}

# ----------------------------------------------------------------------------
# 4. Save results and plots
# ----------------------------------------------------------------------------
write_csv(model_results, "output/tableS1_gbtm_model_diagnostics.csv")
print(model_results)

best_idx <- which.min(model_results$BIC)
best_k <- model_results$Groups[best_idx]
best_deg <- model_results$Degree[best_idx]
cat("\nBest model by BIC: k =", best_k, ", degree =", best_deg, "\n")

# Plot BIC comparison
p_bic <- ggplot(model_results, aes(x = Groups, y = BIC, color = factor(Degree), group = Degree)) +
  geom_line(linewidth = 1) + geom_point(size = 3) +
  labs(title = "BIC by Number of Groups and Polynomial Degree",
       x = "Number of Groups", y = "BIC", color = "Degree") +
  theme_minimal()
ggsave("output/plot_bic_comparison.png", p_bic, width = 8, height = 5)

# Plot AvePP comparison
p_avepp <- ggplot(model_results, aes(x = Groups, y = AvePP, color = factor(Degree), group = Degree)) +
  geom_line(linewidth = 1) + geom_point(size = 3) +
  geom_hline(yintercept = 0.7, linetype = "dashed", color = "red") +
  labs(title = "Average Posterior Probability (AvePP) by Model",
       x = "Number of Groups", y = "AvePP", color = "Degree") +
  theme_minimal()
ggsave("output/plot_avepp_comparison.png", p_avepp, width = 8, height = 5)

cat("\nDiagnostics complete. Results saved to output/\n")
