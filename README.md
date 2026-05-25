# Code Repository: GABA+SSRIs and Depressive Symptom Trajectories

This repository contains all author-generated code underlying the manuscript:

> **"Association Between GABAergic Agents and SSRIs Combination at First Clinical Visit and Depressive Symptom Trajectories: A Study Using Group-Based Trajectory Modeling and Apriori Algorithm"**

## Repository Structure

```
code/
├── LICENSE                            # MIT License
├── README.md                          # This file
├── requirements.txt                   # Python package dependencies
├── r_scripts/                         # R scripts for statistical analyses
│   ├── 00_install_dependencies.R      # One-time R package installation
│   ├── 01_data_preparation.R          # Inclusion/exclusion, analytic sample
│   ├── 02_gbtm_modeling.R             # Group-based trajectory modeling (GBTM)
│   ├── 03_medication_mapping.R        # Drug-to-mechanism mapping
│   ├── 04_table1.R                    # Table 1: baseline characteristics
│   ├── 05_table3_regression.R         # Multinomial logistic regression + predicted probabilities
│   ├── 06_sds_analysis.R              # SDS score change analysis (GLM)
│   └── 07_gbtm_diagnostics.R          # Model comparison diagnostics (Table S1)
└── python_scripts/                    # Python scripts for data mining & network pharmacology
    ├── mechanism_dictionary.py        # Drug-to-mechanism mapping dictionary
    ├── 02_frequent_itemset_mining.py  # Apriori & FP-Growth (FIM)
    └── 03_network_pharmacology_workflow.py  # Target identification & overlap analysis
```

## Software Environment

### R (version 4.4.2)
Key packages:
- `lcmm` — Group-based trajectory modeling
- `nnet` — Multinomial logistic regression
- `dplyr`, `tidyr`, `readr` — Data manipulation
- `broom` — Tidy model outputs
- `ggplot2` — Visualization

### Python (version 3.12.7)
Key packages:
- `mlxtend` — Frequent itemset mining (Apriori, FP-Growth)
- `pandas`, `numpy` — Data processing
- `scipy` — Statistical tests
- `matplotlib`, `seaborn`, `networkx` — Visualization

### Install R dependencies
Open R (or RStudio) and run:
```r
source("r_scripts/00_install_dependencies.R")
```

### Install Python dependencies
```bash
pip install -r requirements.txt
```

## Data

Because the data come from patient electronic health records at Shanghai Mental Health Center, we cannot share the raw individual-level data publicly. Researchers who are eligible to access confidential clinical data can contact the corresponding authors to request de-identified data; this will need Ethics Committee approval.

If you have access to similar data, the code expects these input files in a `data/` folder:
- `raw_ehr_data.csv` — one row per visit, with columns for patient ID, visit date, PHQ-9, SDS, demographics, and prescribed medications
- `drug_targets.csv` — drug-target mapping (we extracted this from DrugBank)
- `depression_genes.csv` — list of depression-related genes from OMIM, TTD, and GeneCards

Output files are written to an `output/` folder.

## How to run the code

Scripts are numbered roughly in the order we used them. The R scripts in Phase 1 and Phase 2 should be run sequentially because later ones read output files from earlier ones:

1. `01_data_preparation.R` → `02_gbtm_modeling.R` → `07_gbtm_diagnostics.R`
2. Then `03_medication_mapping.R`
3. Then `04_table1.R`, `05_table3_regression.R`, `06_sds_analysis.R` (order among these three does not matter)
4. Python scripts can be run independently after the above R outputs are ready.

Key intermediate files:
- `data/analytic_sample.csv` — produced by `01_data_preparation.R`, read by most later scripts
- `output/PHQ_group.csv` — produced by `02_gbtm_modeling.R`, contains trajectory group assignments
- `output/first_visit_groups.csv` — produced by `03_medication_mapping.R`, contains medication groups at first visit

### Phase 1: Data Preparation & Trajectory Modeling (R)
**01_data_preparation.R** — Applies inclusion/exclusion criteria to derive
   the analytic sample (N = 1,876) and defines baseline assessments.

**02_gbtm_modeling.R** — Fits the selected 3-group cubic GBTM model using
   `lcmm::hlme()`, assigns posterior probabilities, and exports trajectory
   group membership.

**07_gbtm_diagnostics.R** — Systematically compares 2–7 groups with linear,
   quadratic, and cubic polynomials; outputs AIC, BIC, ABIC, AvePP, OCC,
   entropy (Table S1).

### Phase 2: Medication Mapping & Statistical Analyses (R)
**03_medication_mapping.R** — Maps trade-name drugs to pharmacological
   mechanisms based on DrugBank classification; defines four mutually exclusive
   medication groups (GABA, SSRIs, GABA+SSRIs, Others).

**04_table1.R** — Generates baseline demographic and clinical characteristics
   by trajectory group with appropriate statistical tests.

**05_table3_regression.R** — Fits multinomial logistic regression models
   (unadjusted, adjusted for demographics, and additionally adjusted for
   baseline PHQ-9 severity). Also computes average predicted probabilities of
   trajectory membership for each medication group (Table S5).

**06_sds_analysis.R** — Evaluates SDS score improvement across medication
   groups using general linear modeling, with and without baseline SDS adjustment.

### Phase 3: Frequent Itemset Mining (Python)
**python_scripts/02_frequent_itemset_mining.py** — Uses `mlxtend` to:
   - Construct FP-trees via FP-Growth (descriptive visualization of co-occurrence)
   - Calculate support values via Apriori (quantitative prevalence estimation)
   - Define the four exposure groups and compute subgroup support by trajectory

### Phase 4: Network Pharmacology (Python + Web Tools)
**python_scripts/03_network_pharmacology_workflow.py** — Documents the
   computational workflow for:
   - Querying DrugBank targets for 6 SSRIs and 9 GABAergic agents
   - Collecting depression-associated genes from OMIM, TTD, and GeneCards
   - Identifying intersecting targets (overlaps computed with Venny 2.1.0)
   - Exporting gene lists for STRING PPI analysis and Cytoscape visualization

   *Note: PPI network construction, topological analysis (CentiScaPe), and
   GO/KEGG enrichment visualization were performed using STRING and Cytoscape
   web interfaces, as described in the script comments.*

## A few analytical notes

- We dichotomized baseline PHQ-9 at 10 (`<10` vs `>=10`) and included it as a covariate in adjusted multinomial models. This was added during revision to address reviewer concerns about baseline imbalance and regression to the mean.
- For the SDS supplementary analysis, we additionally adjusted for baseline SDS as a continuous variable.
- Medication groups were defined using only the first clinical visit prescription, so the exposure is standardized at baseline.
- We considered AvePP > 0.70 and OCC > 5.0 as thresholds for acceptable trajectory classification quality.

## License & citation

This code is released under the MIT License (see `LICENSE`).

If you use this code, please cite our manuscript.

For questions, please contact Yuelong Ji (yuelong.ji@pku.edu.cn).
