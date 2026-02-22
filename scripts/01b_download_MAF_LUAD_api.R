suppressPackageStartupMessages({
  library(TCGAbiolinks)
})

dir.create("data", showWarnings=FALSE)

query_maf <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
)

GDCdownload(query_maf)

maf <- GDCprepare(query_maf)

# Sauvegarde propre
write.table(
  maf,
  file = "data/TCGA_LUAD_MAF.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Saved: data/TCGA_LUAD_MAF.tsv\n")
