library(GEOquery); library(Biobase)

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(dirname(normalizePath(p)))
  }
  getwd()
}
SCRIPT_DIR <- get_script_dir()
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
DATA_DIR   <- file.path(SCRIPT_DIR, "..", "data", "matrix")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
cat("SCRIPT_DIR:", SCRIPT_DIR, "\nDATA_DIR  :", DATA_DIR, "\nOUT_DIR   :", OUT_DIR, "\n\n")
if (!file.exists(file.path(DATA_DIR, "GSE5281_series_matrix.txt")))
  stop("GSE5281_series_matrix.txt not found in ", DATA_DIR)

options(GEOquery.inmemory.gpl = FALSE)
gse <- getGEO(filename = file.path(DATA_DIR, "GSE5281_series_matrix.txt"),
              GSEMatrix = TRUE, getGPL = FALSE)
expr_data <- exprs(gse); pheno_data <- pData(gse)
cat("Loaded:", nrow(expr_data), "probes x", ncol(expr_data), "samples\n\n")

clean_str <- function(x) gsub("\\s+", " ", trimws(gsub("\u00a0", " ", as.character(x))))
lab_from <- function(x) {
  out <- rep(NA_character_, length(x))
  out[grepl("alzheimer", x, ignore.case = TRUE)] <- "AD"
  out[grepl("^normal$|control|non[- ]?dement", x, ignore.case = TRUE)] <- "Control"
  out
}
l1 <- lab_from(clean_str(pheno_data[["disease state:ch1"]]))
l2 <- lab_from(clean_str(pheno_data[["Disease State:ch1"]]))
pheno_data$disease_state <- ifelse(!is.na(l1), l1, l2)
cat("disease_state:\n"); print(table(pheno_data$disease_state, useNA = "ifany"))

canon_region <- function(v) {
  v_low <- tolower(v)
  out <- rep(NA_character_, length(v))
  out[grepl("entorhinal",                          v_low)] <- "Entorhinal Cortex"
  out[grepl("^hip|hippocamp",                      v_low)] <- "Hippocampus"
  out[grepl("medial temporal|\\bmtg\\b",           v_low)] <- "Medial Temporal Gyrus"
  out[grepl("posterior.*cing|\\bpc\\b|cingulate",  v_low)] <- "Posterior Cingulate"
  out[grepl("primary visual|\\bpvc\\b|visual cortex", v_low)] <- "Primary Visual Cortex"
  out[grepl("superior frontal|\\bsfg\\b",          v_low)] <- "Superior Frontal Gyrus"
  out
}
region_candidates <- c("Organ Region:ch1","organ region:ch1","characteristics_ch1.4","source_name_ch1","title")
recover_region <- function(pd) {
  region <- rep(NA_character_, nrow(pd))
  for (col in region_candidates) {
    if (!col %in% colnames(pd)) next
    v <- clean_str(pd[[col]])
    v <- sub("^.*Organ Region:\\s*", "", v, ignore.case = TRUE)
    v <- sub("^brain,\\s*", "", v, ignore.case = TRUE)
    v <- sub("^brain\\s*", "", v, ignore.case = TRUE)
    v <- ifelse(grepl("^EC\\b",  v, ignore.case = TRUE), "Entorhinal Cortex", v)
    v <- ifelse(grepl("^HIP\\b", v, ignore.case = TRUE), "Hippocampus", v)
    v <- ifelse(grepl("^MTG\\b", v, ignore.case = TRUE), "Medial Temporal Gyrus", v)
    v <- ifelse(grepl("^PC\\b",  v, ignore.case = TRUE), "Posterior Cingulate", v)
    v <- ifelse(grepl("^PVC\\b", v, ignore.case = TRUE), "Primary Visual Cortex", v)
    v <- ifelse(grepl("^SFG\\b", v, ignore.case = TRUE), "Superior Frontal Gyrus", v)
    v <- canon_region(v)
    fill <- is.na(region) & !is.na(v) & nzchar(v)
    region[fill] <- v[fill]
  }
  region
}
pheno_data$brain_region <- recover_region(pheno_data)
cat("\nRecovered brain_region:\n"); print(table(pheno_data$brain_region, useNA = "ifany"))
cat("\nCross-tab region x disease:\n"); print(table(pheno_data$brain_region, pheno_data$disease_state, useNA = "ifany"))

tab <- table(pheno_data$brain_region, pheno_data$disease_state)
keep_regions <- rownames(tab)[tab[, "AD"] >= 5 & tab[, "Control"] >= 5]
cat("\nRegions retained:\n"); print(keep_regions)
keep <- !is.na(pheno_data$disease_state) & pheno_data$brain_region %in% keep_regions
cat("\nSamples kept:", sum(keep), "of", nrow(pheno_data), "\n")
print(table(pheno_data$disease_state[keep], pheno_data$brain_region[keep]))

expr_filt <- expr_data[, keep]; pheno_filt <- pheno_data[keep, ]

rds_file  <- file.path(OUT_DIR, "03_gse5281_clean.rds")
expr_csv  <- file.path(OUT_DIR, "03_gse5281_expression.csv")
pheno_csv <- file.path(OUT_DIR, "03_gse5281_metadata.csv")
saveRDS(list(expr = expr_filt, pheno = pheno_filt), file = rds_file)
write.csv(data.frame(probe_id = rownames(expr_filt), expr_filt, check.names = FALSE),
          expr_csv, row.names = FALSE)
pheno_df  <- as.data.frame(pheno_filt, stringsAsFactors = FALSE)
keep_cols <- intersect(c("geo_accession","title","disease_state","brain_region",
                         "Sex:ch1","Age:ch1","Ethnicity:ch1","Genetic Variation:ch1","Cell Type:ch1"),
                       colnames(pheno_df))
write.csv(pheno_df[, keep_cols, drop = FALSE], pheno_csv, row.names = FALSE)

cat("\nSaved files:\n")
for (f in c(rds_file, expr_csv, pheno_csv))
  cat(sprintf("  %-40s exists=%s size=%.1f KB\n", basename(f), file.exists(f), file.info(f)$size/1024))