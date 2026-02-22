suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(data.table)
})

project <- "TCGA-LUAD"

dir.create("data", showWarnings = FALSE, recursive = TRUE)
dir.create("meta", showWarnings = FALSE, recursive = TRUE)

# 1) Query counts
query_exp <- GDCquery(
  project = project,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

# ---- SUBSET to avoid RAM crash ----
# keep only first N files (adjust N if needed)
N <- 120
query_exp$results[[1]] <- query_exp$results[[1]][seq_len(min(N, nrow(query_exp$results[[1]]))), , drop=FALSE]

GDCdownload(query_exp, directory = "data")
se <- GDCprepare(query_exp, directory = "data")

saveRDS(se, file = "data/TCGA_LUAD_counts_SE.rds")

# 2) MAF (Mutect2) (light and fast)
#maf <- GDCquery_Maf(tumor = "LUAD", pipelines = "mutect2")
#fwrite(maf, file = "data/TCGA_LUAD_mutect2.maf.gz", sep = "\t")

cat("Done (subset): TCGA-LUAD expression (SE) downloaded\n")

