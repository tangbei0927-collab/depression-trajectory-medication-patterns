# ============================================================================
# 05_table3_regression.R
# Purpose: Multinomial logistic regression evaluating associations between
#          medication mechanism combination groups and PHQ-9 trajectory groups.
#          Includes unadjusted, adjusted (demographics), and adjusted +
#          baseline PHQ-9 severity models. Also generates predicted
#          probabilities of trajectory membership (Table S5).
# Outputs: table3_multinomial_or_results.csv, tableS5_predicted_probabilities.csv
# ============================================================================

library(nnet)
library(dplyr)
library(broom)
library(readr)

# ----------------------------------------------------------------------------
# 1. Load data
# ----------------------------------------------------------------------------
phq_data <- read_csv("output/PHQ_group.csv")
drug_data <- read_csv("data/analytic_sample.csv")
first_visit <- read_csv("output/first_visit_groups.csv")

# Preprocess missing value codes
drug_data <- drug_data %>%
  mutate(across(everything(), ~ ifelse(. %in% c(-999, -9), NA, .)))

# ----------------------------------------------------------------------------
# 2. Derive baseline PHQ-9 and covariates
# ----------------------------------------------------------------------------
baseline_phq <- drug_data %>%
  group_by(ID) %>%
  summarise(
    baseline_phq9 = first(PHQ_9),
    .groups = "drop"
  ) %>%
  mutate(
    baseline_phq9_cat = factor(
      ifelse(baseline_phq9 < 10, "No_or_mild", "Clinically_significant"),
      levels = c("No_or_mild", "Clinically_significant")
    )
  )

first_non_missing <- function(x) {
  x_nm <- x[!is.na(x)]
  if (length(x_nm) == 0) NA else x_nm[1]
}

covariates <- drug_data %>%
  arrange(ID, visit_order) %>%
  group_by(ID) %>%
  mutate(across(c(sex, age, marriage, education, years_of_working, career, smoke, alcohol),
                ~ first_non_missing(.))) %>%
  slice(1) %>%
  ungroup() %>%
  select(ID, sex, age, marriage, education, years_of_working, career, smoke, alcohol)

# ----------------------------------------------------------------------------
# 3. Merge and prepare analysis dataset
# ----------------------------------------------------------------------------
analysis_data <- phq_data %>%
  left_join(baseline_phq, by = "ID") %>%
  left_join(covariates, by = "ID") %>%
  left_join(first_visit %>% select(ID, med_group), by = "ID") %>%
  filter(!is.na(med_group), !is.na(baseline_phq9_cat)) %>%
  mutate(
    trajectory = factor(trajectory_group,
                        levels = c("Rapid_Decline", "Gradual_Decline", "Worsening")),
    med_group = factor(med_group, levels = c("GABA_SSRIs", "GABA", "SSRIs", "Others")),
    sex = factor(sex),
    marriage = factor(marriage),
    education = factor(education),
    career = factor(career),
    smoke = factor(smoke),
    alcohol = factor(alcohol)
  )

cat("Final analysis N:", nrow(analysis_data), "\n")

# ----------------------------------------------------------------------------
# 4. Fit multinomial logistic regression models
# ----------------------------------------------------------------------------

# Model 1: Unadjusted
model_unadj <- multinom(trajectory ~ med_group, data = analysis_data, trace = FALSE)

# Model 2: Adjusted for demographics and lifestyle (original specification)
model_adj_demo <- multinom(
  trajectory ~ med_group + age + sex + marriage + education +
    years_of_working + career + smoke + alcohol,
  data = analysis_data, trace = FALSE
)

# Model 3: Adjusted + baseline PHQ-9 severity (REVISION)
model_adj_base <- multinom(
  trajectory ~ med_group + age + sex + marriage + education +
    years_of_working + career + smoke + alcohol + baseline_phq9_cat,
  data = analysis_data, trace = FALSE
)

# ----------------------------------------------------------------------------
# 5. Extract OR tables
# ----------------------------------------------------------------------------
extract_or_table <- function(model, model_name) {
  coef_mat <- coef(model)
  se_mat <- summary(model)$standard.errors

  or_df <- data.frame()
  for (outcome in rownames(coef_mat)) {
    for (var in colnames(coef_mat)) {
      or <- exp(coef_mat[outcome, var])
      lower <- exp(coef_mat[outcome, var] - 1.96 * se_mat[outcome, var])
      upper <- exp(coef_mat[outcome, var] + 1.96 * se_mat[outcome, var])
      z <- coef_mat[outcome, var] / se_mat[outcome, var]
      p <- 2 * (1 - pnorm(abs(z)))

      or_df <- rbind(or_df, data.frame(
        Model = model_name,
        Outcome = outcome,
        Variable = var,
        OR = round(or, 3),
        CI_lower = round(lower, 3),
        CI_upper = round(upper, 3),
        P_value = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)),
        stringsAsFactors = FALSE
      ))
    }
  }
  return(or_df)
}

or_unadj <- extract_or_table(model_unadj, "Unadjusted")
or_adj_demo <- extract_or_table(model_adj_demo, "Adjusted_demographics")
or_adj_base <- extract_or_table(model_adj_base, "Adjusted_with_baseline_PHQ9")

or_all <- bind_rows(or_unadj, or_adj_demo, or_adj_base)
write_csv(or_all, "output/table3_multinomial_or_results.csv")

# ----------------------------------------------------------------------------
# 6. Predicted probabilities (Table S5)
# ----------------------------------------------------------------------------
# Average predicted probability of trajectory membership for each medication
# group, holding covariates at their sample means/modes.

# Create reference grid: all medication groups with covariates at reference
cov_means <- analysis_data %>%
  summarise(
    age = mean(age, na.rm = TRUE),
    sex = factor(names(sort(table(sex), decreasing = TRUE))[1]),
    marriage = factor(names(sort(table(marriage), decreasing = TRUE))[1]),
    education = factor(names(sort(table(education), decreasing = TRUE))[1]),
    years_of_working = factor(names(sort(table(years_of_working), decreasing = TRUE))[1]),
    career = factor(names(sort(table(career), decreasing = TRUE))[1]),
    smoke = factor(names(sort(table(smoke), decreasing = TRUE))[1]),
    alcohol = factor(names(sort(table(alcohol), decreasing = TRUE))[1]),
    baseline_phq9_cat = factor("Clinically_significant",
                               levels = c("No_or_mild", "Clinically_significant"))
  )

pred_grid <- expand.grid(
  med_group = levels(analysis_data$med_group)
) %>%
  bind_cols(cov_means)

# Predict from Model 3 (adjusted with baseline PHQ-9)
pred_probs <- predict(model_adj_base, newdata = pred_grid, type = "probs")

pred_table <- data.frame(
  Medication_group = pred_grid$med_group,
  Rapid_Decline_prob = round(pred_probs[, "Rapid_Decline"], 4),
  Gradual_Decline_prob = round(pred_probs[, "Gradual_Decline"], 4),
  Worsening_prob = round(pred_probs[, "Worsening"], 4)
)

write_csv(pred_table, "output/tableS5_predicted_probabilities.csv")

cat("\nPredicted probabilities (Table S5) saved.\n")
print(pred_table)

# ----------------------------------------------------------------------------
# 7. Model fit comparison
# ----------------------------------------------------------------------------
aic_compare <- data.frame(
  Model = c("Unadjusted", "Adjusted (demographics)", "Adjusted + baseline PHQ-9"),
  AIC = c(model_unadj$AIC, model_adj_demo$AIC, model_adj_base$AIC),
  BIC = c(model_unadj$BIC, model_adj_demo$BIC, model_adj_base$BIC)
)
write_csv(aic_compare, "output/model_fit_comparison.csv")

cat("\nModel fit comparison:\n")
print(aic_compare)

cat("\nKey results (Adjusted + baseline PHQ-9, Worsening vs Rapid Decline):\n")
key_results <- or_adj_base %>%
  filter(Outcome == "Worsening", grepl("med_group", Variable)) %>%
  select(Variable, OR, CI_lower, CI_upper, P_value)
print(key_results)
