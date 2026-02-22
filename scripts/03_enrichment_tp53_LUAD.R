suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(msigdbr)
  library(ggplot2)
})

dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create("figures", showWarnings = FALSE, recursive = TRUE)

# Load DESeq2 results
res <- fread("results/deseq2_tp53_MUT_vs_WT_LUAD.csv")

# Significant genes
sig <- res %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) >= 1) %>%
  mutate(ensembl_gene = gsub("\\..*$", "", ensembl_gene))

# Map ENSEMBL → ENTREZ
mapped <- bitr(sig$ensembl_gene,
              fromType = "ENSEMBL",
              toType = "ENTREZID",
              OrgDb = org.Hs.eg.db)

entrez <- unique(mapped$ENTREZID)

# -----------------
# GO enrichment
# -----------------
ego <- enrichGO(
  gene = entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05
)

png("figures/go_dotplot_tp53_LUAD.png", width = 1200, height = 900)
print(dotplot(ego, showCategory = 20) +
        ggtitle("GO BP enrichment (TP53 MUT vs WT, TCGA-LUAD)"))
dev.off()

# -----------------
# KEGG enrichment
# -----------------
ekk <- enrichKEGG(
  gene = entrez,
  organism = "hsa"
)

png("figures/kegg_dotplot_tp53_LUAD.png", width = 1200, height = 900)
print(dotplot(ekk, showCategory = 20) +
        ggtitle("KEGG enrichment (TP53 MUT vs WT, TCGA-LUAD)"))
dev.off()

# -----------------
# Hallmark enrichment
# -----------------
hall <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  dplyr::select(gs_name, entrez_gene = ncbi_gene) %>%
  filter(!is.na(entrez_gene)) %>%
  distinct(gs_name, entrez_gene)

eh <- enricher(
  gene = entrez,
  TERM2GENE = hall
)

png("figures/hallmark_dotplot_tp53_LUAD.png", width = 1200, height = 900)
print(dotplot(eh, showCategory = 15) +
        ggtitle("Hallmark enrichment (TP53 MUT vs WT, TCGA-LUAD)"))
dev.off()

# Save tables
write.csv(as.data.frame(ego),
          "results/go_enrichment_tp53_LUAD.csv",
          row.names = FALSE)

write.csv(as.data.frame(ekk),
          "results/kegg_enrichment_tp53_LUAD.csv",
          row.names = FALSE)

write.csv(as.data.frame(eh),
          "results/hallmark_enrichment_tp53_LUAD.csv",
          row.names = FALSE)

cat("Done: enrichment GO/KEGG/Hallmark (LUAD)\n")
