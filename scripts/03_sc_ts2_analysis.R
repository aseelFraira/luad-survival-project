# =============================================================================
# 03_sc_ts2_analysis.R — Secondary Analysis Part 2: tS2 Signature Analysis
# =============================================================================
# Uses the processed Seurat object to analyze the tS2 transcriptional
# signature in single-cell resolution, comparing malignant tLung cells
# vs normal nLung epithelial cells.
#
# Steps:
#   1. Load processed Seurat object
#   2. Score each cell for tS2 signature (AddModuleScore)
#   3. Compare tS2 scores: tLung epithelial vs nLung epithelial
#   4. Visualize tS2 enrichment on UMAP
#   5. Violin/box plots with statistical tests
#   6. (Optional) Subset epithelial cells for focused trajectory analysis
#
# Input:  data/sc_rna/seurat_lung_processed.rds
# Output: results/sc_ts2_umap.pdf
#         results/sc_ts2_violin_epithelial.pdf
#         results/sc_ts2_boxplot_comparison.pdf
#         results/sc_ts2_dotplot.pdf
#         results/sc_analysis_summary.rds
# =============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)

if (!dir.exists("results")) dir.create("results")

# ─── 1. Load Processed Seurat Object ──────────────────────────────────────
cat("════════════════════════════════════════════════════\n")
cat("  Step 1: Loading processed Seurat object\n")
cat("════════════════════════════════════════════════════\n")

seurat_obj <- readRDS("data/sc_rna/seurat_lung_processed.rds")
cat("  Cells:", ncol(seurat_obj), "\n")
cat("  Clusters:", length(levels(Idents(seurat_obj))), "\n")

# ─── 2. tS2 Module Score ──────────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 2: Calculating tS2 signature scores\n")
cat("════════════════════════════════════════════════════\n")

ts2_genes <- c("IGFBP3", "S100A2", "KRT19")

# Check which genes are present
present <- ts2_genes[ts2_genes %in% rownames(seurat_obj)]
cat("  tS2 genes found:", paste(present, collapse = ", "), "\n")

if (length(present) < 2) {
  stop("Not enough tS2 genes found in the dataset.")
}

# AddModuleScore calculates the average expression of the gene set,
# subtracted by the average expression of a control gene set
seurat_obj <- AddModuleScore(
  seurat_obj,
  features = list(tS2 = present),
  name = "tS2_score"
)
# AddModuleScore appends "1" to the name
colnames(seurat_obj@meta.data)[grep("tS2_score", colnames(seurat_obj@meta.data))] <- "tS2_score"

cat("  tS2 score range:", round(min(seurat_obj$tS2_score), 3), "to",
    round(max(seurat_obj$tS2_score), 3), "\n")

# ─── 3. Visualize tS2 on UMAP ─────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 3: Visualizing tS2 on UMAP\n")
cat("════════════════════════════════════════════════════\n")

pdf("results/sc_ts2_umap.pdf", width = 10, height = 8)
FeaturePlot(seurat_obj, features = "tS2_score",
            pt.size = 0.1, order = TRUE,
            cols = c("lightgrey", "orange", "red", "darkred")) +
  ggtitle("UMAP — tS2 Signature Score (IGFBP3, S100A2, KRT19)") +
  theme_minimal(base_size = 14)
dev.off()
cat("  Saved: results/sc_ts2_umap.pdf\n")

# Side-by-side: nLung vs tLung
pdf("results/sc_ts2_umap_split.pdf", width = 16, height = 7)
FeaturePlot(seurat_obj, features = "tS2_score",
            split.by = "Sample_Origin",
            pt.size = 0.1, order = TRUE,
            cols = c("lightgrey", "orange", "red", "darkred")) &
  theme_minimal(base_size = 14)
dev.off()
cat("  Saved: results/sc_ts2_umap_split.pdf\n")

# ─── 4. Compare tS2 in Epithelial Cells: Tumor vs Normal ──────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 4: Comparing tS2 in epithelial cells\n")
cat("════════════════════════════════════════════════════\n")

# Use the Kim et al. Cell_type annotation to identify epithelial cells
# The dataset annotates them as "Epithelial cells" or similar
if ("Cell_type" %in% colnames(seurat_obj@meta.data)) {
  cat("  Available cell types:\n")
  ct_table <- sort(table(seurat_obj$Cell_type), decreasing = TRUE)
  for (i in seq_along(ct_table)) {
    cat("    ", names(ct_table)[i], ":", ct_table[i], "\n")
  }

  # Identify epithelial-related cell types
  epi_types <- grep("pithelial|Alveolar|Club|AT|Ciliated",
                    names(ct_table), value = TRUE, ignore.case = TRUE)

  if (length(epi_types) == 0) {
    # Fallback: use EPCAM expression to identify epithelial cells
    cat("  No explicit epithelial annotation found. Using EPCAM+ cells.\n")
    if ("EPCAM" %in% rownames(seurat_obj)) {
      epcam_expr <- GetAssayData(seurat_obj, slot = "data")["EPCAM", ]
      seurat_obj$is_epithelial <- epcam_expr > 0
      epi_cells <- WhichCells(seurat_obj, expression = EPCAM > 0)
    } else {
      cat("  EPCAM not found. Using all cells for comparison.\n")
      epi_cells <- colnames(seurat_obj)
    }
  } else {
    cat("  Epithelial cell types:", paste(epi_types, collapse = ", "), "\n")
    epi_cells <- WhichCells(seurat_obj,
                            cells = colnames(seurat_obj)[seurat_obj$Cell_type %in% epi_types])
  }
} else {
  # No Cell_type column — use all cells
  cat("  No Cell_type annotation. Using all cells.\n")
  epi_cells <- colnames(seurat_obj)
}

cat("  Epithelial cells selected:", length(epi_cells), "\n")

# Subset to epithelial cells only
epi_obj <- subset(seurat_obj, cells = epi_cells)

# Create a combined label for comparison
epi_obj$comparison_group <- paste(epi_obj$Sample_Origin,
                                  ifelse(!is.null(epi_obj$Cell_type),
                                         epi_obj$Cell_type, ""),
                                  sep = " - ")

# Violin plot: tS2 score by sample origin (within epithelial cells)
pdf("results/sc_ts2_violin_epithelial.pdf", width = 8, height = 6)
VlnPlot(epi_obj, features = "tS2_score", group.by = "Sample_Origin",
        cols = c("nLung" = "#1F77B4", "tLung" = "#D62728"),
        pt.size = 0) +
  ggtitle("tS2 Score in Epithelial Cells: Normal vs Tumor Lung") +
  xlab("Sample Origin") + ylab("tS2 Module Score") +
  theme_minimal(base_size = 14) +
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA)
dev.off()
cat("  Saved: results/sc_ts2_violin_epithelial.pdf\n")

# Statistical test: Wilcoxon rank-sum
nLung_scores <- epi_obj$tS2_score[epi_obj$Sample_Origin == "nLung"]
tLung_scores <- epi_obj$tS2_score[epi_obj$Sample_Origin == "tLung"]
wilcox_test <- wilcox.test(tLung_scores, nLung_scores, alternative = "greater")

cat("\n  ── Statistical Test ──\n")
cat("  Wilcoxon rank-sum (tLung > nLung):\n")
cat("    p-value:", format(wilcox_test$p.value, digits = 4), "\n")
cat("    Mean tS2 (nLung):", round(mean(nLung_scores), 4), "\n")
cat("    Mean tS2 (tLung):", round(mean(tLung_scores), 4), "\n")

# ─── 5. Dot Plot of tS2 Genes by Cell Type ────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 5: Dot plot of tS2 genes by cell type\n")
cat("════════════════════════════════════════════════════\n")

if ("Cell_type" %in% colnames(seurat_obj@meta.data)) {
  pdf("results/sc_ts2_dotplot.pdf", width = 10, height = 7)
  DotPlot(seurat_obj, features = present, group.by = "Cell_type",
          cols = c("lightgrey", "#D62728")) +
    ggtitle("tS2 Gene Expression Across Cell Types") +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  dev.off()
  cat("  Saved: results/sc_ts2_dotplot.pdf\n")
}

# ─── 6. Box Plot Comparison (Publication Quality) ─────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 6: Publication-quality comparison plot\n")
cat("════════════════════════════════════════════════════\n")

# Plot individual tS2 genes in epithelial cells
pdf("results/sc_ts2_boxplot_comparison.pdf", width = 12, height = 5)
plots <- list()
for (g in present) {
  p <- VlnPlot(epi_obj, features = g, group.by = "Sample_Origin",
               cols = c("nLung" = "#1F77B4", "tLung" = "#D62728"),
               pt.size = 0) +
    ggtitle(g) +
    theme_minimal(base_size = 12) +
    geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
    NoLegend()
  plots[[g]] <- p
}
print(cowplot::plot_grid(plotlist = plots, ncol = 3))
dev.off()
cat("  Saved: results/sc_ts2_boxplot_comparison.pdf\n")

# ─── 7. (Optional) Trajectory Analysis on Epithelial Subset ───────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 7: Trajectory analysis (epithelial subset)\n")
cat("════════════════════════════════════════════════════\n")

tryCatch({
  if (!requireNamespace("monocle3", quietly = TRUE)) {
    cat("  Monocle3 not installed. Skipping trajectory analysis.\n")
    cat("  To install: BiocManager::install('monocle3')\n")
  } else {
    cat("  Monocle3 found. Running trajectory on epithelial cells...\n")
    library(monocle3)
    library(SeuratWrappers)

    # Convert Seurat to cell_data_set
    cds <- as.cell_data_set(epi_obj)
    cds <- cluster_cells(cds)
    cds <- learn_graph(cds)

    pdf("results/sc_trajectory_epithelial.pdf", width = 9, height = 7)
    plot_cells(cds,
               color_cells_by = "Sample_Origin",
               label_cell_groups = FALSE,
               cell_size = 0.5) +
      ggtitle("Pseudotime Trajectory — Epithelial Cells") +
      theme_minimal(base_size = 14)
    dev.off()
    cat("  Saved: results/sc_trajectory_epithelial.pdf\n")
  }
}, error = function(e) {
  cat("  Trajectory analysis skipped:", e$message, "\n")
  cat("  (This is optional and requires monocle3 + SeuratWrappers)\n")
})

# ─── Save Summary ─────────────────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Saving analysis summary\n")
cat("════════════════════════════════════════════════════\n")

saveRDS(list(
  n_epithelial_cells = length(epi_cells),
  n_nLung_epi = length(nLung_scores),
  n_tLung_epi = length(tLung_scores),
  mean_ts2_nLung = mean(nLung_scores),
  mean_ts2_tLung = mean(tLung_scores),
  wilcox_pvalue = wilcox_test$p.value,
  ts2_genes_used = present
), "results/sc_analysis_summary.rds")

cat("  Saved: results/sc_analysis_summary.rds\n")

# ─── Final Report ─────────────────────────────────────────────────────────
cat("\n")
cat("════════════════════════════════════════════════════\n")
cat("  SECONDARY ANALYSIS COMPLETE\n")
cat("════════════════════════════════════════════════════\n")
cat("  Epithelial cells analyzed:", length(epi_cells), "\n")
cat("  tS2 score — nLung mean:", round(mean(nLung_scores), 4), "\n")
cat("  tS2 score — tLung mean:", round(mean(tLung_scores), 4), "\n")
cat("  Wilcoxon p-value:", format(wilcox_test$p.value, digits = 4), "\n")
if (wilcox_test$p.value < 0.05) {
  cat("  → tS2 is SIGNIFICANTLY enriched in tumor epithelial cells ✓\n")
} else {
  cat("  → tS2 difference is NOT significant\n")
}
cat("  Output plots in results/\n")
cat("════════════════════════════════════════════════════\n")
