#suppressPackageStartupMessages({
 # library(TCGAbiolinks)
  #library(data.table)
#})

#dir.create("data", showWarnings = FALSE, recursive = TRUE)

#query_maf <- GDCquery(
 # project = "TCGA-LUAD",
  #data.category = "Simple Nucleotide Variation",
  #data.type = "Masked Somatic Mutation",
  #workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
#)

#GDCdownload(query_maf, directory = "data")
#maf <- GDCprepare(query_maf, directory = "data")

#fwrite(maf, "data/TCGA_LUAD_maf.tsv.gz", sep = "\t")
#cat("Done: LUAD MAF saved to data/TCGA_LUAD_maf.tsv.gz\n")

suppressPackageStartupMessages({
  library(TCGAbiolinks)
})

dir.create("data", showWarnings = FALSE, recursive = TRUE)

# Try: GDCquery_Maf (exists only in some TCGAbiolinks versions)
if ("GDCquery_Maf" %in% ls("package:TCGAbiolinks")) {
  message("Using TCGAbiolinks::GDCquery_Maf ...")
  maf <- TCGAbiolinks::GDCquery_Maf(tumor = "LUAD", pipelines = "mutect2")
  # maf is a data.frame
  out <- "data/TCGA_LUAD_mutect2.maf.tsv.gz"
  message("Saving: ", out)
  con <- gzfile(out, "wt")
  write.table(maf, con, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con)
  quit(save = "no", status = 0)
}

stop("GDCquery_Maf not available in your TCGAbiolinks. We'll use the API method instead.")
