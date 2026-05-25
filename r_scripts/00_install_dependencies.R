# ============================================================================
# 00_install_dependencies.R
# Purpose: Install all R packages required by the analysis pipeline.
# Run this script once before executing the analysis scripts.
# ============================================================================

packages <- c(
  "lcmm",      # Group-based trajectory modeling (GBTM)
  "nnet",      # Multinomial logistic regression
  "dplyr",     # Data manipulation
  "tidyr",     # Data reshaping
  "readr",     # CSV import/export
  "broom",     # Tidy model outputs
  "ggplot2",   # Visualization
  "patchwork", # Multi-panel figure layout
  "stringr",   # String manipulation
  "mice"       # Multiple imputation by chained equations (sensitivity analysis)
)

install_if_missing <- function(pkg) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org/")
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      stop(paste("Failed to install package:", pkg))
    }
  }
}

for (pkg in packages) {
  message("Checking package: ", pkg)
  install_if_missing(pkg)
}

message("\nAll R dependencies installed successfully.")
message("R version: ", R.version.string)
