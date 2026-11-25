# =============================================================
# Script: biolysis/04b_limma_no_pvc.r
# Excludes Primary Visual Cortex, re-fits pooled limma
# Output: outputs/04b_limma_results_no_pvc.csv
# =============================================================

suppressPackageStartupMessages({ library(limma) })

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")

# Reload the same annotated matrix from 04 — but we didn't save it.
# Simpler: recompute from 03 with the same probe->gene logic.
# To avoid duplication, source the core steps from 04 by re-running it? No —
# instead, save the gene matrix from 04 as an .rds in a small patch:

cat("This script requires 04 to also save expr_gene + pheno. See note.\n")