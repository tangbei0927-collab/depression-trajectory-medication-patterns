# ============================================================================
# 02_gbtm_modeling.R
# Purpose: Fit Group-Based Trajectory Models (GBTM) to longitudinal PHQ-9
#          scores using the lcmm package. Identify optimal number of groups
#          and polynomial degree, then assign patients to trajectory groups.
# Note:    For comprehensive model comparison (Table S1), see 07_gbtm_diagnostics.R.
# Outputs: gbtm_best_model.RData, PHQ_group.csv (with class assignments)
# ============================================================================

library(lcmm)
library(dplyr)
library(readr)
library(ggplot2)
library(patchwork)

# ----------------------------------------------------------------------------
# 1. Load analytic sample
# ----------------------------------------------------------------------------
data <- read_csv("data/analytic_sample.csv")

# Keep complete cases for longitudinal modeling
data_long <- data %>%
  filter(!is.na(PHQ_9), !is.na(visit_order), !is.na(ID))

# Normalize time to [0, 1] for numerical stability
data_long <- data_long %>%
  group_by(ID) %>%
  mutate(NormTime = (visit_order - min(visit_order)) / 
                      (max(visit_order) - min(visit_order))) %>%
  ungroup()

# ----------------------------------------------------------------------------
# 2. Fit final selected model: 3-group cubic
# ----------------------------------------------------------------------------
# Based on comprehensive comparison of AIC, BIC, ABIC, AvePP, OCC, entropy,
# trajectory morphology, and clinical interpretability (see 07_gbtm_diagnostics.R),
# the 3-group cubic model was selected.

cat("Fitting single-group model for initial values...\n")
single_model <- hlme(
  fixed = PHQ_9 ~ NormTime + I(NormTime^2) + I(NormTime^3),
  random = ~ -1,
  subject = "ID",
  ng = 1,
  data = data_long,
  maxiter = 500
)

cat("Fitting 3-group cubic model...\n")
final_model <- hlme(
  fixed = PHQ_9 ~ NormTime + I(NormTime^2) + I(NormTime^3),
  mixture = ~ NormTime + I(NormTime^2) + I(NormTime^3),
  random = ~ -1,
  subject = "ID",
  ng = 3,
  data = data_long,
  B = single_model,
  maxiter = 2000,
  convB = 1e-4, convL = 1e-4, convG = 1e-4
)

# ----------------------------------------------------------------------------
# 3. Model summary and classification diagnostics
# ----------------------------------------------------------------------------
cat("\n===== Final Model Summary =====\n")
print(summary(final_model))

cat("\n===== Classification Diagnostics =====\n")
pp <- final_model$pprob[, c("prob1", "prob2", "prob3"), drop = FALSE]
assigned <- final_model$pprob$class
n <- final_model$ns

# AvePP (Average Posterior Probability)
avepp <- mean(sapply(1:nrow(pp), function(i) pp[i, assigned[i]]))

# OCC (Odds of Correct Classification)
occ_values <- sapply(1:nrow(pp), function(i) {
  p_max <- pp[i, assigned[i]]
  p_sum_others <- sum(pp[i, ]) - p_max
  if (p_sum_others == 0) return(Inf)
  return(p_max / p_sum_others)
})
occ <- mean(occ_values[is.finite(occ_values)])

# Entropy
pp_log <- pp * log(pp)
pp_log[is.na(pp_log)] <- 0
entropy <- 1 + sum(pp_log) / (n * log(3))

cat("AvePP:", round(avepp, 3), "\n")
cat("OCC:", round(occ, 3), "\n")
cat("Entropy:", round(entropy, 3), "\n")
cat("AIC:", round(final_model$AIC, 2), "\n")
cat("BIC:", round(final_model$BIC, 2), "\n")

# ----------------------------------------------------------------------------
# 4. Assign trajectory groups and prepare plotting data
# ----------------------------------------------------------------------------
# Extract class assignments from posterior probabilities
class_df <- data.frame(
  ID = unique(data_long$ID),
  class = final_model$pprob$class
)

# Map numeric classes to trajectory labels based on empirical patterns:
#   class = 1 -> Gradual Decline Group
#   class = 2 -> Rapid Decline Group
#   class = 3 -> Worsening Group
# NOTE: Verify these mappings against plotted trajectories if re-running.
class_df <- class_df %>%
  mutate(
    trajectory_group = case_when(
      class == 1 ~ "Gradual_Decline",
      class == 2 ~ "Rapid_Decline",
      class == 3 ~ "Worsening"
    )
  )

data_long <- data_long %>%
  left_join(class_df, by = "ID") %>%
  mutate(
    trajectory_group = factor(trajectory_group,
                              levels = c("Rapid_Decline",
                                         "Gradual_Decline",
                                         "Worsening"))
  )

# Compute group-level mean trajectories with SE
group_trajectory_stats <- data_long %>%
  group_by(visit_order, class) %>%
  summarise(
    mean_score = mean(PHQ_9, na.rm = TRUE),
    se_score = sd(PHQ_9, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# ----------------------------------------------------------------------------
# 5. Plot settings (matching final manuscript figure style)
# ----------------------------------------------------------------------------
theme_set(theme_minimal(base_size = 20))
update_geom_defaults("line", list(linewidth = 1.2))
update_geom_defaults("ribbon", list(alpha = 0.25))

palette3 <- c("#E41A1C", "#3C98C9", "#FFBD39")
group_labels <- c("Gradual Decline Group", "Rapid Decline Group", "Worsening Group")

# ----------------------------------------------------------------------------
# 6. Panel A: Group mean trajectories with SE ribbon
# ----------------------------------------------------------------------------
max_time_point_p1 <- 15

p_1 <- ggplot(group_trajectory_stats,
              aes(x = visit_order, y = mean_score, color = as.factor(class))) +
  geom_ribbon(aes(ymin = mean_score - se_score,
                  ymax = mean_score + se_score,
                  fill = as.factor(class)), color = NA) +
  geom_line(linewidth = 1.4) +
  labs(x = "Time Point", y = "Mean PHQ-9 Score", color = "Group", fill = "Group") +
  scale_color_manual(values = palette3, labels = group_labels, drop = FALSE) +
  scale_fill_manual(values = palette3, labels = group_labels, drop = FALSE) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.05))) +
  scale_x_continuous(
    limits = c(1, max_time_point_p1),
    breaks = c(1, seq(5, max_time_point_p1, by = 5)),
    expand = c(0, 0)
  ) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 18),
    axis.text = element_text(size = 18),
    axis.title = element_text(size = 20, face = "bold"),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 2)),
         fill = guide_legend(override.aes = list(alpha = 0.5)))

# ----------------------------------------------------------------------------
# 7. Panel B: Individual trajectories faceted by group
# ----------------------------------------------------------------------------
max_time_point_p2 <- max(data_long$visit_order, na.rm = TRUE)

p_2 <- ggplot(data_long,
              aes(x = visit_order, y = PHQ_9, group = ID, color = as.factor(class))) +
  geom_line(alpha = 0.25, linewidth = 0.8) +
  labs(x = "Time Point", y = "PHQ-9 Score", color = "Group") +
  scale_color_manual(values = palette3, labels = group_labels, drop = FALSE) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.05))) +
  scale_x_continuous(
    limits = c(1, NA),
    breaks = c(1, seq(5, max_time_point_p2, by = 5)),
    expand = c(0, 0)
  ) +
  facet_wrap(~ class, scales = "free_y", ncol = 3) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 18),
    axis.text = element_text(size = 18),
    axis.title = element_text(size = 20, face = "bold", margin = margin(t = 10, r = 10)),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.6),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    panel.spacing = unit(1.0, "lines"),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 2, alpha = 1)))

# ----------------------------------------------------------------------------
# 8. Save figures (PNG + PDF, high resolution)
# ----------------------------------------------------------------------------
# Panel A
ggsave(
  filename = "output/figure_1a_group_trajectories.png",
  plot = p_1,
  width = 12.5, height = 9.5, units = "in",
  dpi = 600,
  device = ragg::agg_png,
  limitsize = FALSE
)
ggsave(
  filename = "output/figure_1a_group_trajectories.pdf",
  plot = p_1,
  width = 12.5, height = 9.5, units = "in",
  device = cairo_pdf
)

# Panel B
ggsave(
  filename = "output/figure_1b_individual_trajectories.png",
  plot = p_2,
  width = 22, height = 9.5, units = "in",
  dpi = 600,
  device = ragg::agg_png,
  limitsize = FALSE
)
ggsave(
  filename = "output/figure_1b_individual_trajectories.pdf",
  plot = p_2,
  width = 22, height = 9.5, units = "in",
  device = cairo_pdf
)

cat("\nFigures saved to output/:\n")
cat("  - figure_1a_group_trajectories.png / .pdf\n")
cat("  - figure_1b_individual_trajectories.png / .pdf\n")

# ----------------------------------------------------------------------------
# 9. Save trajectory assignments and model
# ----------------------------------------------------------------------------
write_csv(class_df, "output/PHQ_group.csv")
save(final_model, file = "output/gbtm_best_model.RData")

cat("\nTrajectory group assignments saved to output/PHQ_group.csv\n")
cat("Group distribution:\n")
print(table(class_df$trajectory_group))
