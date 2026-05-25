# ============================================================================
# 04_table1.R
# Purpose: Generate Table 1 — characteristics of participants by trajectory group.
# Methods: ANOVA for continuous variables (age); chi-square or Fisher exact
#          test for categorical variables.
# Outputs: table1_characteristics.csv
# ============================================================================

library(dplyr)
library(tidyr)
library(readr)

# ----------------------------------------------------------------------------
# 1. Load data
# ----------------------------------------------------------------------------
phq_data <- read_csv("output/PHQ_group.csv")
drug_data <- read_csv("data/analytic_sample.csv")

# Preprocess missing value codes
drug_data <- drug_data %>%
  mutate(across(everything(), ~ ifelse(. %in% c(-999, -9), NA, .)))

# ----------------------------------------------------------------------------
# 2. Construct one-row-per-patient baseline characteristics
# ----------------------------------------------------------------------------
first_non_missing <- function(x) {
  x_nm <- x[!is.na(x)]
  if (length(x_nm) == 0) NA else x_nm[1]
}

table1_data <- drug_data %>%
  arrange(ID, visit_order) %>%
  group_by(ID) %>%
  mutate(
    across(c(sex, age, marriage, education, years_of_working, career, smoke, alcohol),
           ~ first_non_missing(.))
  ) %>%
  slice(1) %>%
  ungroup() %>%
  left_join(phq_data, by = "ID") %>%
  mutate(
    trajectory = factor(trajectory_group,
                        levels = c("Rapid_Decline", "Gradual_Decline", "Worsening")),
    sex_label = factor(ifelse(sex == 1, "Males", "Females")),
    marriage_label = factor(ifelse(marriage == 1, "Unmarried", "Married")),
    education_label = factor(case_when(
      education == 1 ~ "High_school_or_below",
      education == 2 ~ "College_and_undergraduate",
      education == 3 ~ "Master_or_above"
    ), levels = c("High_school_or_below", "College_and_undergraduate", "Master_or_above")),
    years_working_label = factor(ifelse(years_of_working == 1, "Less_than_2", "Greater_equal_2"),
                                 levels = c("Less_than_2", "Greater_equal_2")),
    career_label = factor(ifelse(career == 1, "Unemployed", "Employed")),
    smoke_label = factor(ifelse(smoke == 1, "No", "Yes")),
    alcohol_label = factor(ifelse(alcohol == 1, "No", "Yes"))
  )

# ----------------------------------------------------------------------------
# 3. Age — continuous variable
# ----------------------------------------------------------------------------
age_summary <- table1_data %>%
  group_by(trajectory) %>%
  summarise(
    n = n(),
    mean_age = mean(age, na.rm = TRUE),
    sd_age = sd(age, na.rm = TRUE),
    .groups = "drop"
  )

age_anova <- aov(age ~ trajectory, data = table1_data)
age_p <- summary(age_anova)[[1]]["trajectory", "Pr(>F)"]

# ----------------------------------------------------------------------------
# 4. Categorical variables
# ----------------------------------------------------------------------------
cat_vars <- c("sex_label", "marriage_label", "education_label",
              "years_working_label", "career_label", "smoke_label",
              "alcohol_label")

cat_results <- data.frame()

for (var in cat_vars) {
  tab <- table(table1_data[[var]], table1_data$trajectory)
  chi_test <- chisq.test(tab)
  expected <- chi_test$expected

  if (any(expected < 5)) {
    fisher_p <- fisher.test(tab)$p.value
    p_val <- format.pval(fisher_p, eps = 0.001)
    test_name <- "Fisher"
  } else {
    p_val <- format.pval(chi_test$p.value, eps = 0.001)
    test_name <- "Chi-square"
  }

  prop_tab <- prop.table(tab, margin = 2)

  for (i in 1:nrow(tab)) {
    level_name <- rownames(tab)[i]
    cat_results <- rbind(cat_results, data.frame(
      Variable = var,
      Level = level_name,
      Rapid_Decline_n = tab[i, "Rapid_Decline"],
      Rapid_Decline_pct = round(prop_tab[i, "Rapid_Decline"] * 100, 2),
      Gradual_Decline_n = tab[i, "Gradual_Decline"],
      Gradual_Decline_pct = round(prop_tab[i, "Gradual_Decline"] * 100, 2),
      Worsening_n = tab[i, "Worsening"],
      Worsening_pct = round(prop_tab[i, "Worsening"] * 100, 2),
      P_value = p_val,
      Test = test_name
    ))
  }
}

# ----------------------------------------------------------------------------
# 5. Combine and export
# ----------------------------------------------------------------------------
age_export <- age_summary %>%
  mutate(
    Variable = "Age",
    Level = "mean (SD)",
    Rapid_Decline_n = NA, Rapid_Decline_pct = NA,
    Gradual_Decline_n = NA, Gradual_Decline_pct = NA,
    Worsening_n = NA, Worsening_pct = NA,
    P_value = format.pval(age_p, eps = 0.001),
    Test = "ANOVA"
  ) %>%
  select(Variable, Level,
         Rapid_Decline_n, Rapid_Decline_pct,
         Gradual_Decline_n, Gradual_Decline_pct,
         Worsening_n, Worsening_pct,
         P_value, Test)

table1_export <- bind_rows(age_export, cat_results)
write_csv(table1_export, "output/table1_characteristics.csv")

cat("Table 1 generated. N =", nrow(table1_data), "\n")
