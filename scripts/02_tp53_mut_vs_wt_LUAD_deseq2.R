library(SummarizedExperiment)
library(DESeq2)
library(data.table)
library(dplyr)
library(ggplot2)
library(tibble)

dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("meta", showWarnings = FALSE, recursive = TRUE)

se <- readRDS("data/TCGA_LUAD_counts_SE.rds")
maf <- fread("data/TCGA_LUAD_maf.tsv.gz")

# Choose one assay explicitly (use "unstranded")
counts <- assay(se, "unstranded")
coldata <- as.data.frame(colData(se))
coldata$barcode <- colnames(counts)

# Keep primary tumors
tumor_idx <- grepl("-01A-", coldata$barcode)
counts <- counts[, tumor_idx]
coldata <- coldata[tumor_idx, , drop=FALSE]

# Harmonize to patient-level IDs (first 12 chars)
coldata$patient <- substr(coldata$barcode, 1, 12)
maf$patient <- substr(maf$Tumor_Sample_Barcode, 1, 12)

# TP53 mutation status by patient
tp53_mut_patients <- unique(maf$patient[maf$Hugo_Symbol == "TP53"])
coldata$tp53_status <- ifelse(coldata$patient %in% tp53_mut_patients, "MUT", "WT")
coldata$tp53_status <- factor(coldata$tp53_status, levels = c("WT","MUT"))

# Diagnostic counts
write.csv(as.data.frame(table(coldata$tp53_status)),
          "meta/tp53_group_counts_LUAD.csv",
          row.names = FALSE)
print(table(coldata$tp53_status))

# Stop early if one group missing (better error message than DESeq2)
if(length(unique(coldata$tp53_status)) < 2) stop("All samples ended up in the same TP53 group. Increase N in script 01 or check MAF fields.")

# Filter low-count genes
keep <- rowSums(counts >= 10) >= 10
counts_f <- counts[keep, ]

dds <- DESeqDataSetFromMatrix(
  countData = round(counts_f),
  colData = coldata,
  design = ~ tp53_status
)

dds <- DESeq(dds)
res <- results(dds, contrast = c("tp53_status","MUT","WT"))

res_df <- as.data.frame(res) %>%
  rownames_to_column("ensembl_gene") %>%
  arrange(padj)

fwrite(res_df, "results/deseq2_tp53_MUT_vs_WT_LUAD.csv")

# Volcano
res_df <- res_df %>%
  mutate(sig = ifelse(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 1, "significant", "ns"))

p <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue), color = sig)) +
  geom_point(alpha = 0.6, size = 1) +
  theme_minimal() +
  labs(title = "TCGA-LUAD: TP53 MUT vs WT (primary tumors)", x = "log2FC", y = "-log10(pvalue)")

ggsave("figures/volcano_tp53_MUT_vs_WT_LUAD.png", p, width = 8, height = 5, dpi = 150)

cat("Done: DESeq2 TP53 MUT vs WT (LUAD)\n")
