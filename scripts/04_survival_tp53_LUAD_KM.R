suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(dplyr)
  library(survival)
  library(survminer)
  library(ggplot2)
})

# -----------------------------
# Helpers
# -----------------------------
pick_first_existing <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  return(NA_character_)
}

# -----------------------------
# Load expression SE (for sample barcodes)
# -----------------------------
se_path <- "data/TCGA_LUAD_counts_SE.rds"
if (!file.exists(se_path)) stop("Missing file: ", se_path)

se <- readRDS(se_path)

# Assay name to get barcodes (any assay works for colnames)
assays_available <- SummarizedExperiment::assayNames(se)
if (length(assays_available) == 0) stop("No assays found in SummarizedExperiment.")
counts <- SummarizedExperiment::assay(se, assays_available[1])

sample_barcodes <- colnames(counts)
patient_id <- substr(sample_barcodes, 1, 12)

sample_df <- data.frame(
  sample_barcode = sample_barcodes,
  patient_id = patient_id,
  stringsAsFactors = FALSE
) %>% distinct(patient_id, .keep_all = TRUE)

message("Patients in expression SE: ", nrow(sample_df))

# -----------------------------
# Load TP53 status (MUT / WT)
# Try to find a previously saved file; otherwise we try to infer from se colData.
# -----------------------------
tp53_file <- pick_first_existing(c(
  "results/tp53_status_by_patient.csv",
  "results/tp53_status_by_sample.csv",
  "meta/tp53_status_by_patient.csv",
  "meta/tp53_status_by_sample.csv"
))

tp53_df <- NULL

if (!is.na(tp53_file)) {
  message("Found TP53 status file: ", tp53_file)
  tp53_df <- read.csv(tp53_file, stringsAsFactors = FALSE)

  # Normalize expected columns
  # Accept either patient_id or barcode column
  if (!("patient_id" %in% colnames(tp53_df))) {
    # Common alternatives
    cand <- intersect(colnames(tp53_df), c("bcr_patient_barcode", "submitter_id", "patient", "case_id", "barcode"))
    if (length(cand) == 0) stop("TP53 file found but no patient identifier column recognized.")
    tp53_df$patient_id <- substr(tp53_df[[cand[1]]], 1, 12)
  }
  if (!("tp53_status" %in% colnames(tp53_df))) {
    cand2 <- intersect(colnames(tp53_df), c("TP53_status", "status", "group", "tp53"))
    if (length(cand2) == 0) stop("TP53 file found but no tp53_status column recognized.")
    tp53_df$tp53_status <- tp53_df[[cand2[1]]]
  }

  tp53_df <- tp53_df %>%
    mutate(patient_id = substr(patient_id, 1, 12)) %>%
    select(patient_id, tp53_status) %>%
    distinct()

} else {
  # Try to infer from colData(se) if previous step added useful columns
  cd <- as.data.frame(SummarizedExperiment::colData(se))
  cd$patient_id <- substr(rownames(cd), 1, 12)

  # Try to locate a TP53-related column
  tp53_cols <- grep("tp53", colnames(cd), ignore.case = TRUE, value = TRUE)

  if (length(tp53_cols) == 0) {
    stop(
      "No TP53 status file found AND no TP53 column found in colData(se).\n",
      "Fix: export TP53 status from your DESeq2 step as CSV, then rerun.\n",
      "Expected file names (any works): results/tp53_status_by_patient.csv or results/tp53_status_by_sample.csv\n",
      "Expected columns: patient_id + tp53_status (MUT/WT)\n"
    )
  }

  message("Trying TP53 column from colData(se): ", tp53_cols[1])
  tp53_df <- cd %>%
    select(patient_id, tp53_status = all_of(tp53_cols[1])) %>%
    mutate(tp53_status = as.character(tp53_status)) %>%
    distinct()

  # Try to coerce to MUT/WT if values are coded
  tp53_df$tp53_status <- ifelse(grepl("mut", tp53_df$tp53_status, ignore.case = TRUE), "MUT",
                               ifelse(grepl("wt|wild", tp53_df$tp53_status, ignore.case = TRUE), "WT", tp53_df$tp53_status))
}

# Keep only WT/MUT
tp53_df <- tp53_df %>% mutate(tp53_status = toupper(tp53_status))
tp53_df <- tp53_df %>% filter(tp53_status %in% c("WT","MUT")) %>% distinct()

message("Patients with TP53 status (WT/MUT): ", nrow(tp53_df))
message("TP53 counts:\n", paste(capture.output(print(table(tp53_df$tp53_status))), collapse="\n"))

# -----------------------------
# Fetch clinical data (Overall survival)
# -----------------------------
clin <- TCGAbiolinks::GDCquery_clinic(project = "TCGA-LUAD", type = "clinical")

# Make sure we have patient_id to merge
# In many returns, submitter_id is the patient barcode (TCGA-XX-XXXX)
if (!("submitter_id" %in% colnames(clin))) {
  # fallback: try other common id columns
  idcand <- intersect(colnames(clin), c("bcr_patient_barcode", "case_submitter_id", "case_id"))
  if (length(idcand) == 0) stop("Clinical table has no recognized patient ID column.")
  clin$submitter_id <- clin[[idcand[1]]]
}

clin <- clin %>%
  mutate(patient_id = substr(submitter_id, 1, 12)) %>%
  mutate(
    vital_status = tolower(as.character(vital_status)),
    event = ifelse(vital_status %in% c("dead", "deceased"), 1, 0),
    time = suppressWarnings(as.numeric(ifelse(!is.na(days_to_death) & days_to_death != "",
                                             days_to_death, days_to_last_follow_up)))
  ) %>%
  filter(!is.na(time) & time > 0) %>%
  select(patient_id, time, event, vital_status)

message("Clinical patients with valid OS time: ", nrow(clin))

# -----------------------------
# Merge + survival analysis
# -----------------------------
df <- sample_df %>%
  left_join(tp53_df, by = "patient_id") %>%
  left_join(clin, by = "patient_id") %>%
  filter(tp53_status %in% c("WT","MUT")) %>%
  filter(!is.na(time) & !is.na(event)) %>%
  mutate(tp53_status = factor(tp53_status, levels = c("WT","MUT")))

message("Final merged patients for KM: ", nrow(df))
message("KM group sizes:\n", paste(capture.output(print(table(df$tp53_status))), collapse="\n"))

# Save merged table
write.csv(df, "results/survival_table_tp53_LUAD.csv", row.names = FALSE)

# Fit
fit <- survfit(Surv(time, event) ~ tp53_status, data = df)

# Log-rank p
survdiff_res <- survdiff(Surv(time, event) ~ tp53_status, data = df)

# Cox HR
cox <- coxph(Surv(time, event) ~ tp53_status, data = df)
cox_sum <- summary(cox)

# Plot
p <- ggsurvplot(
  fit,
  data = df,
  risk.table = TRUE,
  pval = TRUE,
  conf.int = FALSE,
  legend.title = "TP53",
  legend.labs = c("WT", "MUT"),
  xlab = "Days",
  ylab = "Overall survival probability",
  title = "TCGA-LUAD Overall Survival: TP53 MUT vs WT"
)

ggsave("figures/KM_TP53_MUT_vs_WT_LUAD.png", plot = print(p), width = 9, height = 7, dpi = 160)

# Save summary
sink("results/survival_summary_tp53_LUAD.txt")
cat("TCGA-LUAD OS Survival: TP53 MUT vs WT\n")
cat("===================================\n\n")

cat("N patients used:\n")
print(table(df$tp53_status))
cat("\n")

cat("Log-rank test (survdiff):\n")
print(survdiff_res)
cat("\n")

cat("Cox PH (tp53_status MUT vs WT):\n")
print(cox_sum)
cat("\n")
sink()

message("Saved: figures/KM_TP53_MUT_vs_WT_LUAD.png")
message("Saved: results/survival_table_tp53_LUAD.csv")
message("Saved: results/survival_summary_tp53_LUAD.txt")
