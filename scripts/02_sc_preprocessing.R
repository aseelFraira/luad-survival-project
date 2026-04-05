# =============================================================================
# 02_sc_preprocessing.R — Secondary Analysis Part 1: Seurat Preprocessing
# =============================================================================
# Loads the lung subset (88K nLung + tLung cells), builds a Seurat object,
# runs QC, normalization, clustering, UMAP, and cell type annotation.
#
# Steps:
#   1. Load lung_subset_matrix.rds
#   2. Create Seurat object
#   3. QC filtering (mito ≤20%, genes 200-10,000)
#   4. Normalize + find variable features
#   5. PCA + elbow plot
#   6. UMAP + clustering
#   7. Cell type annotation using markers
#   8. Save processed Seurat object
#
# Input:  data/sc_rna/lung_subset_matrix.rds
# Output: data/sc_rna/seurat_lung_processed.rds
#         results/sc_qc_violin.pdf
#         results/sc_elbow_plot.pdf
#         results/sc_umap_clusters.pdf
#         results/sc_umap_sample_origin.pdf
#         results/sc_umap_celltypes.pdf
#         results/sc_celltype_markers.pdf
# =============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)

if (!dir.exists("results")) dir.create("results")

# ─── 1. Load Lung Subset ──────────────────────────────────────────────────
cat("════════════════════════════════════════════════════\n")
cat("  Step 1: Loading lung subset data\n")
cat("════════════════════════════════════════════════════\n")

dat <- readRDS("data/sc_rna/lung_subset_matrix.rds")
mat  <- dat[["matrix"]]
meta <- dat[["metadata"]]
rm(dat); gc(verbose = FALSE)

cat("  Matrix:", nrow(mat), "genes x", ncol(mat), "cells\n")
cat("  nLung:", sum(meta$Sample_Origin == "nLung"), "\n")
cat("  tLung:", sum(meta$Sample_Origin == "tLung"), "\n")

# ─── 2. Create Seurat Object ──────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 2: Creating Seurat object\n")
cat("════════════════════════════════════════════════════\n")

# The data is already log2(TPM+1) normalized, so we put it in the "data" slot
# Seurat expects genes as rows, cells as columns
seurat_obj <- CreateSeuratObject(
  counts = mat,
  meta.data = meta %>%
    mutate(row_id = Index) %>%
    tibble::column_to_rownames("row_id"),
  project = "LUAD_tS2",
  min.cells = 3,
  min.features = 200
)

# Since data is already log2TPM, set it as the normalized data
seurat_obj <- SetAssayData(seurat_obj, slot = "data", new.data = GetAssayData(seurat_obj, slot = "counts"))

# Free the original matrix
rm(mat); gc(verbose = FALSE)

cat("  Seurat object:", ncol(seurat_obj), "cells,", nrow(seurat_obj), "genes\n")

# ─── 3. Quality Control ───────────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 3: Quality control filtering\n")
cat("════════════════════════════════════════════════════\n")

# Calculate mitochondrial percentage
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

# Calculate number of genes detected per cell
cat("  Before QC:", ncol(seurat_obj), "cells\n")
cat("  Median genes/cell:", median(seurat_obj$nFeature_RNA), "\n")
cat("  Median UMIs/cell:", median(seurat_obj$nCount_RNA), "\n")
cat("  Median mito%:", round(median(seurat_obj$percent.mt), 1), "%\n")

# QC violin plots
pdf("results/sc_qc_violin.pdf", width = 12, height = 5)
VlnPlot(seurat_obj,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
        group.by = "Sample_Origin",
        pt.size = 0, ncol = 3) +
  plot_annotation(title = "QC Metrics: nLung vs tLung")
dev.off()
cat("  Saved: results/sc_qc_violin.pdf\n")

# Apply QC filters: mito ≤ 20%, genes 200-10,000
seurat_obj <- subset(seurat_obj,
                     subset = percent.mt <= 20 &
                       nFeature_RNA >= 200 &
                       nFeature_RNA <= 10000)

cat("  After QC:", ncol(seurat_obj), "cells\n")

# ─── 4. Normalization & Variable Features ─────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 4: Finding variable features\n")
cat("════════════════════════════════════════════════════\n")

# Data is already normalized (log2TPM), so we just find variable features
# and scale for PCA
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst",
                                   nfeatures = 2000)

cat("  Top 10 variable features:\n")
top10 <- head(VariableFeatures(seurat_obj), 10)
cat("   ", paste(top10, collapse = ", "), "\n")

# Scale data (centers and scales each gene across cells)
cat("  Scaling data...\n")
seurat_obj <- ScaleData(seurat_obj, verbose = FALSE)

# ─── 5. PCA + Elbow Plot ──────────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 5: PCA dimensionality reduction\n")
cat("════════════════════════════════════════════════════\n")

seurat_obj <- RunPCA(seurat_obj, npcs = 50, verbose = FALSE)

pdf("results/sc_elbow_plot.pdf", width = 7, height = 5)
ElbowPlot(seurat_obj, ndims = 50) +
  ggtitle("PCA Elbow Plot — Select Significant PCs") +
  geom_vline(xintercept = 20, linetype = "dashed", color = "red") +
  annotate("text", x = 22, y = max(Stdev(seurat_obj[["pca"]])) * 0.8,
           label = "PC 20", color = "red", hjust = 0)
dev.off()
cat("  Saved: results/sc_elbow_plot.pdf\n")

# Use first 20 PCs (typical for large scRNA-seq datasets)
n_pcs <- 20
cat("  Using", n_pcs, "PCs for downstream analysis\n")

# ─── 6. UMAP + Clustering ─────────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 6: UMAP and clustering\n")
cat("════════════════════════════════════════════════════\n")

seurat_obj <- FindNeighbors(seurat_obj, dims = 1:n_pcs, verbose = FALSE)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5, verbose = FALSE)
seurat_obj <- RunUMAP(seurat_obj, dims = 1:n_pcs, verbose = FALSE)

n_clusters <- length(levels(Idents(seurat_obj)))
cat("  Found", n_clusters, "clusters at resolution 0.5\n")

# UMAP by cluster
pdf("results/sc_umap_clusters.pdf", width = 9, height = 7)
DimPlot(seurat_obj, reduction = "umap", label = TRUE, label.size = 5,
        pt.size = 0.1) +
  ggtitle("UMAP — Cell Clusters") +
  theme_minimal(base_size = 14)
dev.off()
cat("  Saved: results/sc_umap_clusters.pdf\n")

# UMAP by sample origin (nLung vs tLung)
pdf("results/sc_umap_sample_origin.pdf", width = 9, height = 7)
DimPlot(seurat_obj, reduction = "umap", group.by = "Sample_Origin",
        cols = c("nLung" = "#1F77B4", "tLung" = "#D62728"),
        pt.size = 0.1) +
  ggtitle("UMAP — Normal Lung (nLung) vs Tumor Lung (tLung)") +
  theme_minimal(base_size = 14)
dev.off()
cat("  Saved: results/sc_umap_sample_origin.pdf\n")

# ─── 7. Cell Type Annotation ──────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 7: Cell type annotation using canonical markers\n")
cat("════════════════════════════════════════════════════\n")

# If the dataset already has Cell_type annotations (from Kim et al.), use them
if ("Cell_type" %in% colnames(seurat_obj@meta.data)) {
  cat("  Dataset has pre-annotated Cell_type from Kim et al.\n")
  cell_types <- table(seurat_obj$Cell_type)
  cat("  Cell types found:\n")
  for (ct in names(sort(cell_types, decreasing = TRUE))) {
    cat("    ", ct, ":", cell_types[ct], "\n")
  }

  # UMAP colored by original cell type annotation
  pdf("results/sc_umap_celltypes.pdf", width = 11, height = 7)
  DimPlot(seurat_obj, reduction = "umap", group.by = "Cell_type",
          pt.size = 0.1, label = TRUE, label.size = 3, repel = TRUE) +
    ggtitle("UMAP — Cell Types (Kim et al. annotation)") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "right")
  dev.off()
  cat("  Saved: results/sc_umap_celltypes.pdf\n")
}

# Plot canonical marker genes to validate annotations
marker_genes <- c(
  # Epithelial markers
  "EPCAM", "KRT18", "KRT19",
  # AT1 markers
  "AGER", "PDPN",
  # AT2 markers
  "SFTPC", "SFTPA1",
  # Club cell markers
  "SCGB1A1", "SCGB3A2",
  # Ciliated cell markers
  "FOXJ1", "TPPP3",
  # Immune markers
  "PTPRC",  # CD45 (pan-immune)
  "CD3E",   # T cells
  "CD68",   # Macrophages
  # tS2 signature genes
  "IGFBP3", "S100A2"
)

# Keep only markers that exist in the dataset
marker_genes <- marker_genes[marker_genes %in% rownames(seurat_obj)]
cat("  Plotting", length(marker_genes), "marker genes\n")

pdf("results/sc_celltype_markers.pdf", width = 16, height = 12)
FeaturePlot(seurat_obj, features = marker_genes,
            pt.size = 0.1, ncol = 4,
            cols = c("lightgrey", "#D62728")) &
  theme_minimal(base_size = 10)
dev.off()
cat("  Saved: results/sc_celltype_markers.pdf\n")

# ─── 8. Save Processed Seurat Object ──────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 8: Saving processed Seurat object\n")
cat("════════════════════════════════════════════════════\n")

saveRDS(seurat_obj, "data/sc_rna/seurat_lung_processed.rds")
cat("  Saved: data/sc_rna/seurat_lung_processed.rds\n")
cat("  File size:", round(file.size("data/sc_rna/seurat_lung_processed.rds") / 1e6, 1), "MB\n")

# ─── Final Report ─────────────────────────────────────────────────────────
cat("\n")
cat("════════════════════════════════════════════════════\n")
cat("  SC PREPROCESSING COMPLETE\n")
cat("════════════════════════════════════════════════════\n")
cat("  Cells after QC:", ncol(seurat_obj), "\n")
cat("  Clusters found:", n_clusters, "\n")
cat("  nLung cells:", sum(seurat_obj$Sample_Origin == "nLung"), "\n")
cat("  tLung cells:", sum(seurat_obj$Sample_Origin == "tLung"), "\n")
cat("  Output plots in results/\n")
cat("  Next: Run 03_sc_ts2_analysis.R\n")
cat("════════════════════════════════════════════════════\n")
