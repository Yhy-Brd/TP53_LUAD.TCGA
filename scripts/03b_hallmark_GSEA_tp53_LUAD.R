suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
  library(msigdbr)
})

infile <- "results/deseq2_tp53_MUT_vs_WT_LUAD.csv"
out_csv <- "results/hallmark_GSEA_tp53_LUAD.csv"
out_png <- "figures/hallmark_GSEA_dotplot_tp53_LUAD.png"

res <- read.csv(infile, stringsAsFactors = FALSE)

# --- Your DE file uses ENSEMBL IDs in column 'ensembl_gene'
if (!("ensembl_gene" %in% colnames(res))) stop("Column 'ensembl_gene' not found.")
if (!("stat" %in% colnames(res))) stop("Column 'stat' not found (needed for ranking).")

# clean Ensembl version suffix if present
res$ensembl_gene <- gsub("\\..*$", "", res$ensembl_gene)

# build ranked list (use DESeq2 Wald stat)
df <- res %>%
  select(gene = ensembl_gene, score = stat) %>%
  filter(!is.na(gene), gene != "", !is.na(score), is.finite(score)) %>%
  group_by(gene) %>%
  slice_max(order_by = abs(score), n = 1, with_ties = FALSE) %>%
  ungroup()

geneList <- df$score
names(geneList) <- df$gene
geneList <- sort(geneList, decreasing = TRUE)

cat("GeneList size:", length(geneList), "\n")
cat("--> Example input gene IDs:", paste(head(names(geneList), 6), collapse=","), "\n")

# Hallmark TERM2GENE using ENSEMBL from msigdbr
hallmark <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  select(gs_name, ensembl_gene) %>%
  mutate(ensembl_gene = gsub("\\..*$", "", ensembl_gene)) %>%
  filter(!is.na(ensembl_gene), ensembl_gene != "") %>%
  distinct(gs_name, ensembl_gene)

# overlap sanity check
overlap <- sum(names(geneList) %in% hallmark$ensembl_gene)
cat("Overlap genes with Hallmark:", overlap, "\n")
if (overlap < 50) warning("Low overlap with Hallmark (", overlap, "). Results may be weak.")

gsea <- GSEA(
  geneList = geneList,
  TERM2GENE = hallmark,
  pvalueCutoff = 0.25,   # GSEA often uses 0.25 as exploratory threshold
  verbose = FALSE
)

gsea_df <- as.data.frame(gsea)
write.csv(gsea_df, out_csv, row.names = FALSE)

dir.create("figures", showWarnings = FALSE, recursive = TRUE)

if (nrow(gsea_df) == 0) {
  png(out_png, width = 1400, height = 900, res = 150)
  plot.new()
  text(0.5, 0.5, "No Hallmark sets pass the cutoff.\nTry pvalueCutoff=1 and filter later.", cex=1.2)
  dev.off()
  cat("No significant results. Saved placeholder:", out_png, "\n")
} else {
  png(out_png, width = 1400, height = 900, res = 150)
  print(dotplot(gsea, showCategory = 15) + ggtitle("Hallmark GSEA (TP53 MUT vs WT, TCGA-LUAD)"))
  dev.off()
  cat("Saved:", out_png, "\n")
}

cat("Saved:", out_csv, "\n")
