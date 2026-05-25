# ============================================================================
# 06_sds_analysis.R
# Purpose: Evaluate SDS score improvement across medication groups using
#          general linear modeling. Compares unadjusted, adjusted for
#          demographics, and additionally adjusted for baseline SDS models.
# Outputs: sds_analysis_comparison.csv, sds_model_fit.csv
# ============================================================================

library(dplyr)
library(broom)
library(readr)

# ----------------------------------------------------------------------------
# 1. Load data
# ----------------------------------------------------------------------------
drug_data <- read_csv("data/analytic_sample.csv")
first_visit <- read_csv("output/first_visit_groups.csv")

# Preprocess missing value codes
drug_data <- drug_data %>%
  mutate(across(everything(), ~ ifelse(. %in% c(-999, -9), NA, .)))

# ----------------------------------------------------------------------------
# 2. Derive SDS change and covariates
# ----------------------------------------------------------------------------
first_non_missing <- function(x) {
  x_nm <- x[!is.na(x)]
  if (length(x_nm) == 0) NA else x_nm[1]
}

sds_summary <- drug_data %>%
  arrange(ID, visit_order) %>%
  group_by(ID) %>%
  summarise(
    first_sds = first(SDS),
    last_sds = last(SDS),
    sds_change = first_sds - last_sds,  # positive = improvement (reduction)
    sex = first_non_missing(sex),
    age = first_non_missing(age),
    marriage = first_non_missing(marriage),
    education = first_non_missing(education),
    years_of_working = first_non_missing(years_of_working),
    career = first_non_missing(career),
    smoke = first_non_missing(smoke),
    alcohol = first_non_missing(alcohol),
    .groups = "drop"
  ) %>%
  left_join(first_visit %>% select(ID, med_group), by = "ID") %>%
  filter(!is.na(sds_change), !is.na(first_sds), !is.na(med_group)) %>%
  mutate(
    med_group = factor(med_group, levels = c("GABA_SSRIs", "GABA", "SSRIs", "Others"))
  )

cat("N with complete SDS data:", nrow(sds_summary), "\n")

# ----------------------------------------------------------------------------
# 3. Fit linear models
# ----------------------------------------------------------------------------

# Model A: Unadjusted
model_unadjusted <- lm(sds_change ~ med_group, data = sds_summary)

# Model B: Adjusted for demographic and lifestyle variables
covariates <- "age + sex + marriage + education + years_of_working + career + smoke + alcohol"
model_adjusted <- lm(
  as.formula(paste("sds_change ~ med_group +", covariates)),
  data = sds_summary
)

# Model C: Additional adjustment for baseline SDS (REVISION)
model_baseline <- lm(
  as.formula(paste("sds_change ~ med_group +", covariates, "+ first_sds")),
  data = sds_summary
)

# ----------------------------------------------------------------------------
# 4. Extract coefficients
# ----------------------------------------------------------------------------
extract_coef <- function(model, model_name) {
  tidy(model, conf.int = TRUE) %>%
    filter(grepl("med_group", term)) %>%
    mutate(
      Model = model_name,
      Beta = round(estimate, 3),
      CI_lower = round(conf.low, 3),
      CI_upper = round(conf.high, 3),
      P_value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    ) %>%
    select(Model, term, Beta, CI_lower, CI_upper, P_value)
}

coef_unadjusted <- extract_coef(model_unadjusted, "Model_A_Unadjusted")
coef_adjusted   <- extract_coef(model_adjusted,   "Model_B_Adjusted")
coef_baseline   <- extract_coef(model_baseline,   "Model_C_plus_baseline_SDS")

sds_results <- bind_rows(coef_unadjusted, coef_adjusted, coef_baseline)
write_csv(sds_results, "output/sds_analysis_comparison.csv")

# ----------------------------------------------------------------------------
# 5. Model fit comparison
# ----------------------------------------------------------------------------
model_compare <- data.frame(
  Model = c("Model_A_Unadjusted", "Model_B_Adjusted", "Model_C_plus_baseline_SDS"),
  R_squared = round(c(
    summary(model_unadjusted)$r.squared,
    summary(model_adjusted)$r.squared,
    summary(model_baseline)$r.squared
  ), 3),
  Adj_R_squared = round(c(
    summary(model_unadjusted)$adj.r.squared,
    summary(model_adjusted)$adj.r.squared,
    summary(model_baseline)$adj.r.squared
  ), 3),
  AIC = round(c(AIC(model_unadjusted), AIC(model_adjusted), AIC(model_baseline)), 1)
)
write_csv(model_compare, "output/sds_model_fit.csv")

cat("\nSDS analysis results:\n")
print(sds_results)

cat("\nModel fit comparison:\n")
print(model_compare)
