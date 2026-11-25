# =============================================================
# Script: 01_load_gse5281.R
# Purpose: Load GSE5281 series matrix locally, inspect phenotype
# =============================================================

library(GEOquery)
library(Biobase)

# IMPORTANT: prevent GEOquery from trying to download GPL570
options(GEOquery.inmemory.gpl = FALSE)

# ---- Load series matrix WITHOUT fetching the platform ----
gse <- getGEO(
  filename    = "data/matrix/GSE5281_series_matrix.txt",
  GSEMatrix   = TRUE,
  getGPL      = FALSE      # <-- this stops the GPL570 download
)

# ---- Extract expression + phenotype ----
expr_data  <- exprs(gse)
pheno_data <- pData(gse)

# ---- Quick inspection ----
cat("Expression matrix dimensions (probes x samples):\n")
print(dim(expr_data))

cat("\nRange of expression values (check if log2-transformed):\n")
print(range(expr_data, na.rm = TRUE))

cat("\nPhenotype columns:\n")
print(colnames(pheno_data))

cat("\nFirst 3 rows of phenotype metadata:\n")
print(pheno_data[1:3, ])

# ---- Find disease / group columns and tabulate ----
candidate_cols <- grep(
  "disease|diagnos|group|state|condition|status",
  colnames(pheno_data), ignore.case = TRUE, value = TRUE
)
print(candidate_cols)

for (col in candidate_cols) {
  cat("\n---", col, "---\n")
  print(table(pheno_data[[col]], useNA = "ifany"))
}