# =============================================================
# Script: biolysis/00_inspect_datasets.r
# Purpose: Audit tissue / region / disease composition of every
#          series matrix in data/matrix/, WITHOUT doing DEA
# Output: outputs/00_dataset_audit.csv
#         outputs/00_dataset_audit.txt
# =============================================================

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
DATA_DIR   <- file.path(SCRIPT_DIR, "..", "data", "matrix")
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

mat_files <- list.files(DATA_DIR, pattern = "_series_matrix\\.txt$",
                        full.names = TRUE)
cat("Found", length(mat_files), "series matrix files\n\n")

# Regex patterns to categorize tissue strings
classify_tissue <- function(s) {
  s <- tolower(s)
  out <- rep(NA_character_, length(s))
  out[grepl("entorhinal",               s)] <- "Entorhinal Cortex"
  out[grepl("hippocamp",                 s)] <- "Hippocampus"
  out[grepl("middle temporal|mtg|medial temporal", s)] <- "Middle Temporal Gyrus"
  out[grepl("posterior cingul",          s)] <- "Posterior Cingulate"
  out[grepl("superior frontal|sfg",      s)] <- "Superior Frontal Gyrus"
  out[grepl("primary visual|pvc",        s)] <- "Primary Visual Cortex"
  out[grepl("prefrontal|pfc|frontal cortex|frontal lobe|fc\\b", s)] <- "Prefrontal Cortex"
  out[grepl("temporal cortex",           s)] <- "Temporal Cortex"
  out[grepl("cerebell",                  s)] <- "Cerebellum"
  out[grepl("occipital",                 s)] <- "Occipital Cortex"
  out[grepl("parietal",                  s)] <- "Parietal Cortex"
  out[grepl("^brain$|brain tissue",      s)] <- "Brain (unspecified)"
  out[is.na(out) & !is.na(s) & s != ""] <- "Other/Unspecified"
  out
}

audit_rows <- list()

for (f in mat_files) {
  gse_id <- sub("_series_matrix\\.txt$", "", basename(f))
  cat("==========================================================\n")
  cat("Inspecting", gse_id, "\n")
  
  info <- tryCatch({
    gse <- getGEO(filename = f, GSEMatrix = TRUE, getGPL = FALSE)
    expr  <- exprs(gse)
    pheno <- pData(gse)
    
    # Candidate tissue columns: source_name_ch1, title, description, all characteristics_ch1*
    tissue_cols <- grep("source_name|title|description|characteristics_ch1|organ|tissue",
                        colnames(pheno), ignore.case = TRUE, value = TRUE)
    
    # Compose one string per sample = union of all tissue columns
    tissue_str <- apply(pheno[, tissue_cols, drop = FALSE], 1, function(row) {
      paste(na.omit(as.character(row)), collapse = " | ")
    })
    
    tissue_cat <- classify_tissue(tissue_str)
    region_counts <- table(tissue_cat)
    
    # Also grab disease column counts to know what's usable
    disease_col <- NA
    for (col in colnames(pheno)) {
      v <- tolower(as.character(pheno[[col]]))
      has_ad   <- grepl("alzheimer|\\bad\\b|affected|dementia", v)
      has_ctrl <- grepl("^normal$|control|non[- ]?dement|unaffected", v)
      if (sum(has_ad) >= 5 && sum(has_ctrl) >= 5 &&
          sum(has_ad | has_ctrl) >= 0.7 * nrow(pheno)) {
        disease_col <- col
        disease_counts <- c(AD = sum(has_ad), Control = sum(has_ctrl))
        break
      }
    }
    if (is.na(disease_col)) {
      disease_counts <- c(AD = 0, Control = 0)
    } else {
      disease_counts <- c(AD = sum(has_ad), Control = sum(has_ctrl))
    }
    
    info <- data.frame(
      gse               = gse_id,
      n_samples         = ncol(expr),
      n_probes          = nrow(expr),
      platform          = as.character(pheno$platform_id[1]),
      n_regions         = length(unique(na.omit(tissue_cat))),
      region_summary    = paste(names(sort(region_counts, decreasing = TRUE)),
                                region_counts,
                                sep = "=", collapse = "; "),
      n_disease_cols    = if (is.na(disease_col)) 0 else 1,
      disease_col       = if (is.na(disease_col)) "" else disease_col,
      n_AD              = disease_counts["AD"],
      n_Control         = disease_counts["Control"],
      stringsAsFactors  = FALSE
    )
    
    cat("  Samples:", info$n_samples, " Probes:", info$n_probes,
        " Platform:", info$platform, "\n")
    cat("  Regions:\n")
    for (r in names(sort(region_counts, decreasing = TRUE)))
      cat(sprintf("    %-28s %4d\n", r, region_counts[[r]]))
    cat("  Disease:", info$disease_col,
        "(AD =", info$n_AD, ", Control =", info$n_Control, ")\n")
    
    info
  }, error = function(e) {
    cat("  ERROR:", conditionMessage(e), "\n")
    data.frame(
      gse = gse_id, n_samples = NA, n_probes = NA, platform = NA,
      n_regions = NA, region_summary = paste("ERROR:", conditionMessage(e)),
      n_disease_cols = NA, disease_col = NA, n_AD = NA, n_Control = NA,
      stringsAsFactors = FALSE
    )
  })
  
  audit_rows[[gse_id]] <- info
}

audit <- do.call(rbind, audit_rows)
rownames(audit) <- NULL

# Reorder for readability
audit <- audit[order(-audit$n_samples), ]

write.csv(audit, file.path(OUT_DIR, "00_dataset_audit.csv"), row.names = FALSE)

# Also write a human-readable summary
sink(file.path(OUT_DIR, "00_dataset_audit.txt"))
cat("DATASET AUDIT SUMMARY\n")
cat("=====================\n\n")
for (i in seq_len(nrow(audit))) {
  cat(sprintf("[%s]\n", audit$gse[i]))
  cat(sprintf("  Samples      : %s\n", audit$n_samples[i]))
  cat(sprintf("  Probes       : %s\n", audit$n_probes[i]))
  cat(sprintf("  Platform     : %s\n", audit$platform[i]))
  cat(sprintf("  # Regions    : %s\n", audit$n_regions[i]))
  cat(sprintf("  Region detail: %s\n", audit$region_summary[i]))
  cat(sprintf("  Disease col  : %s\n", audit$disease_col[i]))
  cat(sprintf("  AD / Control : %s / %s\n", audit$n_AD[i], audit$n_Control[i]))
  cat("\n")
}
sink()

cat("\nSaved audit to outputs/00_dataset_audit.csv and .txt\n")
cat("\n=== COMPACT TABLE ===\n")
print(audit[, c("gse","n_samples","platform","n_regions",
                "n_AD","n_Control","region_summary")])