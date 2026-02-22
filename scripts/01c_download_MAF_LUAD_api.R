suppressPackageStartupMessages({
  library(jsonlite)
})

dir.create("data", showWarnings = FALSE, recursive = TRUE)

# This endpoint returns a MAF for TCGA-LUAD (open access)
url <- "https://api.gdc.cancer.gov/ssms/aggregation?filters=%7B%22op%22%3A%22and%22%2C%22content%22%3A%5B%7B%22op%22%3A%22in%22%2C%22content%22%3A%7B%22field%22%3A%22cases.project.project_id%22%2C%22value%22%3A%5B%22TCGA-LUAD%22%5D%7D%7D%5D%7D"

# NOTE: GDC often provides MAF through the "files" endpoint; to avoid fragile guessing,
# easiest is to reuse TCGAbiolinks for data download. If this API changes, use the query method below.

stop("API direct MAF download can vary. Prefer installing a TCGAbiolinks version with GDCquery_Maf, or use maftools + curated MAF file.")
