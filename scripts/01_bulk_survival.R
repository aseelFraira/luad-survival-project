# =============================================================================
# 01_bulk_survival.R — Main Analysis: TCGA-LUAD Bulk RNA-seq Survival
# =============================================================================
# Analyzes the tS2 transcriptional signature (IGFBP3, S100A2, KRT19) in
# TCGA-LUAD bulk RNA-seq data to test whether high tS2 expression predicts
# poor overall survival.
#
# Steps:
#   1. Load TCGA-LUAD SummarizedExperiment
#   2. DESeq2 normalization
#   3. Filter low-expression genes
#   4. Calculate tS2 score per patient
#   5. Stratify: High (≥75th pctl) vs Low (≤25th pctl)
#   6. Kaplan-Meier survival + log-rank test
#   7. Heatmap of tS2 genes
#   8. DEG analysis (High vs Low) + volcano plot
#   9. Pathway enrichment (ORA via clusterProfiler)
#
# Input:  data/tcga_bulk/tcga_luad_se.rds
# Output: results/ts2_survival_km.pdf
#         results/ts2_heatmap.pdf
#         results/ts2_volcano.pdf
#         results/ts2_pathway_enrichment.pdf
#         results/bulk_analysis_summary.rds
# =============================================================================

library(SummarizedExperiment)
library(DESeq2)
library(survival)
library(survminer)
library(dplyr)
library(ggplot2)
library(pheatmap)

# Ensure results directory exists
if (!dir.exists("results")) dir.create("results")

# ─── 1. Load TCGA-LUAD Data ────────────────────────────────────────────────
cat("════════════════════════════════════════════════════\n")
cat("  Step 1: Loading TCGA-LUAD data\n")
cat("════════════════════════════════════════════════════\n")

tcga_se <- readRDS("data/tcga_bulk/tcga_luad_se.rds")
cat("  Loaded:", ncol(tcga_se), "samples,", nrow(tcga_se), "genes\n")

# Keep only primary tumor samples (barcode type "01")
sample_types <- substr(colnames(tcga_se), 14, 15)
tcga_se <- tcga_se[, sample_types == "01"]
cat("  After filtering to primary tumors:", ncol(tcga_se), "samples\n")

# ─── 2. DESeq2 Normalization ───────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 2: DESeq2 normalization\n")
cat("════════════════════════════════════════════════════\n")

# Extract raw counts (unstranded)
if ("unstranded" %in% assayNames(tcga_se)) {
  counts_raw <- assay(tcga_se, "unstranded")
} else {
  counts_raw <- assay(tcga_se, 1)
}

# Create a minimal DESeq2 dataset (no design, just for normalization)
col_data <- data.frame(condition = rep("tumor", ncol(tcga_se)),
                       row.names = colnames(tcga_se))
dds <- DESeqDataSetFromMatrix(
  countData = round(counts_raw),  # DESeq2 requires integers
  colData   = col_data,
  design    = ~ 1
)

# Estimate size factors for normalization
dds <- estimateSizeFactors(dds)
normalized_counts <- counts(dds, normalized = TRUE)
cat("  DESeq2 normalization complete\n")
cat("  Size factor range:", round(min(sizeFactors(dds)), 2), "-",
    round(max(sizeFactors(dds)), 2), "\n")

# ─── 3. Filter Low-Expression Genes ────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 3: Filtering low-expression genes\n")
cat("════════════════════════════════════════════════════\n")

# Keep genes expressed in at least 10% of samples with count ≥ 10
keep <- rowSums(normalized_counts >= 10) >= (ncol(normalized_counts) * 0.1)
normalized_counts <- normalized_counts[keep, ]
cat("  Genes after filtering:", nrow(normalized_counts), "\n")

# Log2 transform for scoring
log_counts <- log2(normalized_counts + 1)

# ─── 4. Calculate tS2 Score ────────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 4: Calculating tS2 signature scores\n")
cat("════════════════════════════════════════════════════\n")

ts2_genes <- c("IGFBP3", "S100A2", "KRT19")

# Map gene symbols — TCGAbiolinks stores Ensembl IDs as rownames with gene_name in rowData
row_info <- as.data.frame(rowData(tcga_se))
gene_map <- row_info %>%
  filter(gene_name %in% ts2_genes) %>%
  select(gene_id, gene_name)

# Remove duplicates (keep first occurrence)
gene_map <- gene_map[!duplicated(gene_map$gene_name), ]

if (nrow(gene_map) < 3) {
  stop("Could not find all tS2 genes. Found: ",
       paste(gene_map$gene_name, collapse = ", "))
}

cat("  Gene mapping:\n")
for (i in seq_len(nrow(gene_map))) {
  cat("    ", gene_map$gene_name[i], "->", gene_map$gene_id[i], "\n")
}

# Extract tS2 gene expression and compute mean score per patient
target_ids <- gene_map$gene_id
target_ids <- target_ids[target_ids %in% rownames(log_counts)]
ts2_expr <- log_counts[target_ids, ]
ts2_scores <- colMeans(ts2_expr)
cat("  tS2 score range:", round(min(ts2_scores), 2), "-",
    round(max(ts2_scores), 2), "\n")

# ─── 5. Stratify Patients: High vs Low (Quartile Split) ───────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 5: Stratifying patients (25th/75th percentile)\n")
cat("════════════════════════════════════════════════════\n")

q25 <- quantile(ts2_scores, 0.25)
q75 <- quantile(ts2_scores, 0.75)
cat("  25th percentile:", round(q25, 3), "\n")
cat("  75th percentile:", round(q75, 3), "\n")

# Extract clinical data
clinical <- as.data.frame(colData(tcga_se))

# Survival status: Alive = 0 (censored), Dead = 1 (event)
clinical$status <- ifelse(clinical$vital_status == "Dead", 1, 0)

# Survival time: days_to_death if dead, days_to_last_follow_up if alive
clinical$time <- as.numeric(ifelse(
  clinical$status == 1,
  clinical$days_to_death,
  clinical$days_to_last_follow_up
))

# Add tS2 scores
clinical$ts2_score <- ts2_scores[rownames(clinical)]

# Assign groups
clinical$ts2_group <- case_when(
  clinical$ts2_score >= q75 ~ "High tS2",
  clinical$ts2_score <= q25 ~ "Low tS2",
  TRUE ~ "Mid tS2"
)

# Filter to valid survival data and High/Low groups only
surv_data <- clinical %>%
  filter(!is.na(time), time > 0, ts2_group %in% c("High tS2", "Low tS2"))

cat("  High tS2 patients:", sum(surv_data$ts2_group == "High tS2"), "\n")
cat("  Low tS2 patients: ", sum(surv_data$ts2_group == "Low tS2"), "\n")

# ─── 6. Kaplan-Meier Survival Analysis ────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 6: Kaplan-Meier survival analysis\n")
cat("════════════════════════════════════════════════════\n")

surv_obj <- Surv(time = surv_data$time, event = surv_data$status)
fit <- survfit(surv_obj ~ ts2_group, data = surv_data)

# Log-rank test
log_rank_p <- surv_pvalue(fit)$pval
cat("  Log-rank p-value:", format(log_rank_p, digits = 4), "\n")

# Save KM plot
pdf("results/ts2_survival_km.pdf", width = 9, height = 7)
km_plot <- ggsurvplot(
  fit, data = surv_data,
  pval = TRUE, conf.int = TRUE,
  risk.table = TRUE, risk.table.col = "strata",
  title = "TCGA-LUAD: tS2 Signature (IGFBP3, S100A2, KRT19) Overall Survival",
  subtitle = "Stratified by 25th/75th percentile of mean tS2 expression",
  xlab = "Time (Days)",
  ylab = "Survival Probability",
  legend.title = "tS2 Group",
  legend.labs = c("High tS2 (≥75th pctl)", "Low tS2 (≤25th pctl)"),
  palette = c("#D62728", "#1F77B4"),
  ggtheme = theme_minimal(base_size = 14),
  font.main = c(16, "bold"),
  font.x = c(13), font.y = c(13)
)
print(km_plot)
dev.off()
cat("  Saved: results/ts2_survival_km.pdf\n")

# ─── 7. Heatmap of tS2 Genes ──────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 7: Generating tS2 heatmap\n")
cat("════════════════════════════════════════════════════\n")

# Get samples in High/Low groups, ordered
heatmap_samples <- surv_data %>%
  arrange(ts2_group) %>%
  pull(rownames(.))

# Subset to tS2 genes for those samples (use gene symbols for labels)
heatmap_mat <- log_counts[target_ids, heatmap_samples]
rownames(heatmap_mat) <- gene_map$gene_name[match(rownames(heatmap_mat), gene_map$gene_id)]

# Scale rows (z-score per gene)
heatmap_mat_scaled <- t(scale(t(heatmap_mat)))

# Annotation bar
anno_col <- data.frame(
  Group = surv_data[heatmap_samples, "ts2_group"],
  row.names = heatmap_samples
)
anno_colors <- list(Group = c("High tS2" = "#D62728", "Low tS2" = "#1F77B4"))

pdf("results/ts2_heatmap.pdf", width = 12, height = 4)
pheatmap(
  heatmap_mat_scaled,
  annotation_col = anno_col,
  annotation_colors = anno_colors,
  cluster_cols = FALSE,
  cluster_rows = TRUE,
  show_colnames = FALSE,
  main = "tS2 Signature Gene Expression (Z-score) — High vs Low Groups",
  color = colorRampPalette(c("#1F77B4", "white", "#D62728"))(100),
  fontsize_row = 12
)
dev.off()
cat("  Saved: results/ts2_heatmap.pdf\n")

# ─── 8. DEG Analysis: High vs Low ─────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 8: Differential expression (High vs Low tS2)\n")
cat("════════════════════════════════════════════════════\n")

# Create DESeq2 dataset with High/Low as design
deg_samples <- rownames(surv_data)
deg_counts <- round(counts_raw[, deg_samples])
deg_coldata <- data.frame(
  group = factor(surv_data$ts2_group, levels = c("Low tS2", "High tS2")),
  row.names = deg_samples
)

dds_deg <- DESeqDataSetFromMatrix(
  countData = deg_counts,
  colData   = deg_coldata,
  design    = ~ group
)

# Filter low counts
dds_deg <- dds_deg[rowSums(counts(dds_deg) >= 10) >= 10, ]

# Run DESeq2
dds_deg <- DESeq(dds_deg)
res <- results(dds_deg, contrast = c("group", "High tS2", "Low tS2"),
               alpha = 0.05)

# Add gene symbols
res_df <- as.data.frame(res) %>%
  mutate(gene_id = rownames(res)) %>%
  left_join(row_info %>% select(gene_id, gene_name), by = "gene_id") %>%
  filter(!is.na(padj))

sig_up   <- sum(res_df$padj < 0.05 & res_df$log2FoldChange > 1, na.rm = TRUE)
sig_down <- sum(res_df$padj < 0.05 & res_df$log2FoldChange < -1, na.rm = TRUE)
cat("  Significant DEGs (padj<0.05, |log2FC|>1):\n")
cat("    Upregulated in High tS2:", sig_up, "\n")
cat("    Downregulated in High tS2:", sig_down, "\n")

# Volcano plot
res_df$significance <- case_when(
  res_df$padj < 0.05 & res_df$log2FoldChange > 1  ~ "Up",
  res_df$padj < 0.05 & res_df$log2FoldChange < -1 ~ "Down",
  TRUE ~ "NS"
)

# Label tS2 genes
res_df$label <- ifelse(res_df$gene_name %in% ts2_genes, res_df$gene_name, "")

pdf("results/ts2_volcano.pdf", width = 9, height = 7)
ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = significance), alpha = 0.5, size = 1) +
  geom_text(aes(label = label), vjust = -0.5, hjust = 0.5, size = 4,
            fontface = "bold", color = "black") +
  scale_color_manual(values = c("Up" = "#D62728", "Down" = "#1F77B4", "NS" = "grey70")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  labs(
    title = "Differential Expression: High tS2 vs Low tS2",
    subtitle = paste0(sig_up, " up / ", sig_down, " down (padj<0.05, |log2FC|>1)"),
    x = "Log2 Fold Change",
    y = "-Log10(Adjusted P-value)",
    color = "Direction"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "bottom")
dev.off()
cat("  Saved: results/ts2_volcano.pdf\n")

# ─── 9. Pathway Enrichment (ORA) ──────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Step 9: Pathway enrichment analysis\n")
cat("════════════════════════════════════════════════════\n")

# Try to run pathway enrichment if clusterProfiler is available
tryCatch({
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    BiocManager::install("clusterProfiler", ask = FALSE)
  }
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    BiocManager::install("org.Hs.eg.db", ask = FALSE)
  }
  library(clusterProfiler)
  library(org.Hs.eg.db)

  # Get upregulated gene symbols
  up_genes <- res_df %>%
    filter(padj < 0.05, log2FoldChange > 1) %>%
    pull(gene_name) %>%
    na.omit()

  if (length(up_genes) >= 10) {
    # GO Biological Process enrichment
    ego <- enrichGO(
      gene     = up_genes,
      OrgDb    = org.Hs.eg.db,
      keyType  = "SYMBOL",
      ont      = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.2
    )

    if (nrow(as.data.frame(ego)) > 0) {
      pdf("results/ts2_pathway_enrichment.pdf", width = 10, height = 8)
      print(dotplot(ego, showCategory = 20,
                    title = "GO Biological Process: Genes Upregulated in High tS2"))
      dev.off()
      cat("  Saved: results/ts2_pathway_enrichment.pdf\n")
    } else {
      cat("  No significantly enriched GO terms found\n")
    }
  } else {
    cat("  Not enough upregulated genes for enrichment analysis\n")
  }
}, error = function(e) {
  cat("  Pathway enrichment skipped:", e$message, "\n")
  cat("  (Install clusterProfiler and org.Hs.eg.db to enable)\n")
})

# ─── Save Summary ─────────────────────────────────────────────────────────
cat("\n════════════════════════════════════════════════════\n")
cat("  Saving results summary\n")
cat("════════════════════════════════════════════════════\n")

saveRDS(list(
  km_fit      = fit,
  surv_data   = surv_data,
  log_rank_p  = log_rank_p,
  deg_results = res_df,
  ts2_scores  = ts2_scores
), "results/bulk_analysis_summary.rds")

cat("  Saved: results/bulk_analysis_summary.rds\n")

# ─── Final Report ─────────────────────────────────────────────────────────
cat("\n")
cat("════════════════════════════════════════════════════\n")
cat("  MAIN ANALYSIS COMPLETE\n")
cat("════════════════════════════════════════════════════\n")
cat("  Samples analyzed:", nrow(surv_data), "\n")
cat("  Log-rank p-value:", format(log_rank_p, digits = 6), "\n")
cat("  Significant DEGs:", sig_up, "up /", sig_down, "down\n")
cat("  Output files in results/\n")
cat("════════════════════════════════════════════════════\n")
