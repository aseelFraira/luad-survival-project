# Setup Bioinformatics Environment for LUAD Project
# Installs BiocManager and necessary packages for TCGA, GEO, and Single-Cell analysis.

if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")

# Required package list
packages <- c(
  "TCGAbiolinks", 
  "GEOquery", 
  "DESeq2", 
  "Seurat", 
  "SummarizedExperiment", 
  "survival", 
  "survminer",
  "dplyr",
  "ggplot2"
)

# Install missing packages
new_packages <- packages[!(packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) {
  print(paste("Installing:", paste(new_packages, collapse = ", ")))
  BiocManager::install(new_packages, ask = FALSE)
} else {
  print("All required packages are already installed.")
}

# Verification
for (p in packages) {
  if (requireNamespace(p, quietly = TRUE)) {
    cat(p, "loaded successfully.\n")
  } else {
    stop(paste("Failed to load", p))
  }
}
