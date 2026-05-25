# ============================================================================
# 03_medication_mapping.R
# Purpose: Map trade-name medications to pharmacological mechanisms based on
#          DrugBank classification and pharmacological principles. Define
#          medication mechanism combination groups at first clinical visit.
# Outputs: medication_mechanisms.csv, first_visit_groups.csv
# ============================================================================

library(dplyr)
library(readr)
library(stringr)

# ----------------------------------------------------------------------------
# 1. Load analytic sample with medication records
# ----------------------------------------------------------------------------
data <- read_csv("data/analytic_sample.csv")

# ----------------------------------------------------------------------------
# 2. Define drug-to-mechanism mapping dictionary
# ----------------------------------------------------------------------------
# Medications were recorded under multiple trade names in the EHR.
# All medications were mapped to their corresponding pharmacological mechanisms
# based on pharmacological principles and authoritative standards (DrugBank).
mechanism_dict <- list(
  # SSRIs
  "sertraline" = "SSRIs", "paroxetine" = "SSRIs", "vortioxetine" = "SSRIs",
  "fluoxetine" = "SSRIs", "citalopram" = "SSRIs", "fluvoxamine" = "SSRIs",
  # SARI
  "trazodone" = "SARI",
  # 5-HT1A partial agonists
  "tandospirone" = "5HT1A_agonist", "buspirone" = "5HT1A_agonist",
  # Dopamine receptor antagonists (atypical antipsychotics)
  "aripiprazole" = "Dopamine_5HT_antagonist",
  # SNRIs
  "venlafaxine" = "SNRIs", "duloxetine" = "SNRIs", "milnacipran" = "SNRIs",
  # NaSSA
  "mirtazapine" = "NaSSA",
  # DNRIs
  "bupropion" = "DNRIs",
  # Dopamine-5-HT receptor antagonists
  "olanzapine" = "Dopamine_5HT_antagonist", "quetiapine" = "Dopamine_5HT_antagonist",
  "risperidone" = "Dopamine_5HT_antagonist", "paliperidone" = "Dopamine_5HT_antagonist",
  "ziprasidone" = "Dopamine_5HT_antagonist", "lurasidone" = "Dopamine_5HT_antagonist",
  "clozapine" = "Dopamine_5HT_antagonist", "perospirone" = "Dopamine_5HT_antagonist",
  "blonanserin" = "Dopamine_5HT_antagonist",
  # GABAergic agents
  "zolpidem" = "GABAergic", "zopiclone" = "GABAergic", "valproate" = "GABAergic",
  "alprazolam" = "GABAergic", "estazolam" = "GABAergic", "diazepam" = "GABAergic",
  "lorazepam" = "GABAergic", "clonazepam" = "GABAergic", "oxazepam" = "GABAergic",
  # Melatonin receptor agonists
  "agomelatine" = "Melatonin_agonist",
  # TCAs
  "clomipramine" = "TCAs", "amitriptyline" = "TCAs",
  # Tetracyclics
  "mianserin" = "Tetracyclic", "melitracen" = "Tetracyclic",
  # Sodium channel blockers
  "lamotrigine" = "Na_channel_blocker", "carbamazepine" = "Na_channel_blocker",
  # Beta blockers
  "propranolol" = "Beta_blocker", "metoprolol" = "Beta_blocker",
  # Anticholinergics
  "trihexyphenidyl" = "Anticholinergic",
  # Multi-target (lithium)
  "lithium" = "Multi_target",
  # Others / TCM (Traditional Chinese Medicine)
  "Shumian_capsule" = "Other", "Tianmeng" = "Other", "Peiyuantongnao" = "Other",
  "Qinyuan" = "Other", "Daying_tablet" = "Other", "Yixinbadiran" = "Other",
  # Vitamins / minerals
  "vitamin_B6" = "Other", "oxalic_acid" = "Other", "sodium" = "Other"
)

# ----------------------------------------------------------------------------
# 3. Map drugs to mechanisms at first visit
# ----------------------------------------------------------------------------
# Assume drug columns are named drug_1, drug_2, ..., drug_n
drug_cols <- grep("^drug_", names(data), value = TRUE)

first_visit <- data %>%
  group_by(ID) %>%
  slice_min(visit_order, n = 1, with_ties = FALSE) %>%
  ungroup()

# Extract all unique drugs per patient at first visit
get_mechanisms <- function(row) {
  drugs <- na.omit(as.character(row[drug_cols]))
  drugs <- drugs[drugs != ""]
  mechs <- unlist(mechanism_dict[drugs])
  mechs <- mechs[!is.na(mechs)]
  unique(mechs)
}

first_visit$mechanism_list <- apply(first_visit, 1, get_mechanisms)
first_visit$mechanism_str <- sapply(first_visit$mechanism_list,
                                     function(x) paste(sort(x), collapse = ", "))

# ----------------------------------------------------------------------------
# 4. Define four mutually exclusive medication groups
# ----------------------------------------------------------------------------
# Based on support ranking from Apriori analysis, the top three combinations
# were: GABAergic only, SSRIs only, GABA+SSRIs. All others combined.
first_visit <- first_visit %>%
  mutate(
    has_gaba = str_detect(mechanism_str, "GABAergic"),
    has_ssri = str_detect(mechanism_str, "SSRIs"),
    med_group = case_when(
      has_gaba & has_ssri ~ "GABA_SSRIs",
      has_gaba & !has_ssri ~ "GABA",
      !has_gaba & has_ssri ~ "SSRIs",
      TRUE ~ "Others"
    ),
    med_group = factor(med_group, levels = c("GABA_SSRIs", "GABA", "SSRIs", "Others"))
  )

# ----------------------------------------------------------------------------
# 5. Save outputs
# ----------------------------------------------------------------------------
write_csv(first_visit %>% select(ID, mechanism_list, mechanism_str, med_group),
          "output/first_visit_groups.csv")

cat("Medication mapping complete.\n")
cat("Group distribution at first visit:\n")
print(table(first_visit$med_group))
