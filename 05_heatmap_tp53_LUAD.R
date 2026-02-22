#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(pheatmap)
  library(data.table)
  library(SummarizedExperiment)
})

# ----------------------------
# 1) Load data
# ----------------------------
se <- readRDS("data/TCGA_LUAD_counts_SE.rds")
res <- fread("results/deseq2_tp53_MUT_vs_WT_LUAD.csv")
tp53_status <- fread("results/tp53_status_by_patient.csv")

# ----------------------------
# 2) Prepare expression matrix
# ----------------------------
dds <- DESeqDataSetFromMatrix(
  countData = assay(se),
  colData = colData(se),
  design = ~ 1
)

dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

# ----------------------------
# 3) Select top DE genes
# ----------------------------
res <- res[!is.na(padj)]
top_genes <- res[order(padj)][1:50, ensembl_gene]

expr <- norm_counts[top_genes, ]

# ----------------------------
# 4) Match TP53 status to samples
# ----------------------------
sample_patients <- sub("^((TCGA-[^-]+-[^-]+)).*$", "\\1", colnames(expr))

ann <- data.frame(
  tp53_status = tp53_status$tp53_status[
    match(sample_patients, tp53_status$patient_id)
  ]
)
rownames(ann) <- colnames(expr)

# Keep only samples with known status
keep <- !is.na(ann$tp53_status)
expr <- expr[, keep]
ann <- ann[keep, , drop=FALSE]

# ----------------------------
# 5) Z-score scaling
# ----------------------------
expr_scaled <- t(scale(t(log2(expr + 1))))

# ----------------------------
# 6) Plot heatmap
# ----------------------------
dir.create("figures", showWarnings = FALSE)

pheatmap(
  expr_scaled,
  annotation_col = ann,
  show_colnames = FALSE,
  show_rownames = FALSE,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  fontsize = 10,
  main = "Top 50 DE genes (TP53 MUT vs WT, TCGA-LUAD)",
  filename = "figures/heatmap_tp53_MUT_vs_WT_LUAD.png",
  width = 8,
  height = 10
)

cat("Saved: figures/heatmap_tp53_MUT_vs_WT_LUAD.png\n")
