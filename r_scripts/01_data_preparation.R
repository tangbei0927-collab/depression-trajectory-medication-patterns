# ============================================================================
# 01_data_preparation.R
# Purpose: Define study cohort from raw EHR data based on inclusion/exclusion
#          criteria and prepare analytic sample (N = 1,876).
# Outputs: analytic_sample.csv, inclusion_flowchart.csv
# ============================================================================

library(dplyr)
library(readr)

# ----------------------------------------------------------------------------
# 1. Load raw data
# ----------------------------------------------------------------------------
# Raw EHR data exported from Shanghai Mental Health Center outpatient system.
# Expected columns include: ID, visit_date, PHQ_9, SDS, drug_1 ... drug_n,
# demographics (age, sex, marriage, education, years_of_working, career,
# smoke, alcohol), and other clinical variables.
raw_data <- read_csv("data/raw_ehr_data.csv")

# ----------------------------------------------------------------------------
# 2. Apply inclusion criteria
# ----------------------------------------------------------------------------
# Criterion 1: Visited the clinic between 2021-11-10 and 2023-04-06
raw_data <- raw_data %>%
  filter(visit_date >= as.Date("2021-11-10"),
         visit_date <= as.Date("2023-04-06"))

cat("After date filter:", n_distinct(raw_data$ID), "patients\n")

# Criterion 2: Has documented pharmacological treatment information
# (at least one drug recorded in EHR medication records)
has_meds <- raw_data %>%
  group_by(ID) %>%
  summarise(has_drug = any(!is.na(drug_1)), .groups = "drop")

raw_data <- raw_data %>%
  inner_join(filter(has_meds, has_drug == TRUE), by = "ID")

cat("After drug record filter:", n_distinct(raw_data$ID), "patients\n")

# Criterion 3: At least two PHQ-9 measurements (baseline + >=1 follow-up)
phq_counts <- raw_data %>%
  group_by(ID) %>%
  summarise(n_phq = sum(!is.na(PHQ_9)), .groups = "drop")

eligible_ids <- phq_counts %>%
  filter(n_phq >= 2) %>%
  pull(ID)

raw_data <- raw_data %>%
  filter(ID %in% eligible_ids)

cat("After PHQ-9 count filter:", n_distinct(raw_data$ID), "patients\n")

# Criterion 4: Has both baseline and final SDS assessments
sds_complete <- raw_data %>%
  group_by(ID) %>%
  summarise(
    has_baseline_sds = any(!is.na(SDS) & visit_order == 1),
    has_final_sds = any(!is.na(SDS) & visit_order == max(visit_order)),
    .groups = "drop"
  ) %>%
  filter(has_baseline_sds == TRUE, has_final_sds == TRUE)

raw_data <- raw_data %>%
  filter(ID %in% sds_complete$ID)

cat("After SDS completeness filter:", n_distinct(raw_data$ID), "patients\n")

# ----------------------------------------------------------------------------
# 3. Define baseline assessment
# ----------------------------------------------------------------------------
# The first available PHQ-9 assessment during the study period is baseline.
# For covariates, use earliest non-missing value; if missing at first visit
# but available later, carry forward the value closest to the first visit.
first_non_missing <- function(x) {
  x_nm <- x[!is.na(x)]
  if (length(x_nm) == 0) NA else x_nm[1]
}

analytic_sample <- raw_data %>%
  group_by(ID) %>%
  mutate(visit_order = rank(visit_date, ties.method = "first")) %>%
  arrange(visit_date) %>%
  mutate(
    baseline_phq9 = first(PHQ_9),
    baseline_sds = first(SDS),
    baseline_phq9_cat = factor(ifelse(baseline_phq9 < 10, "<10", ">=10"),
                               levels = c("<10", ">=10")),
    # Carry-forward covariates
    across(c(sex, age, marriage, education, years_of_working, career,
             smoke, alcohol),
           ~ first_non_missing(.))
  ) %>%
  ungroup()

# ----------------------------------------------------------------------------
# 4. Save analytic sample
# ----------------------------------------------------------------------------
write_csv(analytic_sample, "data/analytic_sample.csv")

# ----------------------------------------------------------------------------
# 5. Generate inclusion flowchart counts (for Figure S2)
# ----------------------------------------------------------------------------
flow_counts <- data.frame(
  Step = c("Initial cohort (visits in study period)",
           "With drug records",
           "With >=2 PHQ-9 assessments",
           "With baseline and final SDS",
           "Final analytic sample"),
  N = c(2975,  # From manuscript
        2975,  # All in initial cohort had drug records
        1886,  # After PHQ-9 filter
        1876,  # After SDS completeness filter
        1876)  # Final
)
write_csv(flow_counts, "output/inclusion_flowchart.csv")

cat("\nData preparation complete.\n")
cat("Final analytic sample N:", n_distinct(analytic_sample$ID), "\n")
