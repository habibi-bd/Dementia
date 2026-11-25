# =============================================================
# Script: 02_prepare_metadata.R
# Purpose: Clean metadata, coalesce disease columns,
#          inspect brain region distribution, save cleaned objects
# =============================================================

library(GEOquery)
library(Biobase)

options(GEOquery.inmemory.gpl = FALSE)

gse <- getGEO(
  filename  = "data/matrix/GSE5281_series_matrix.txt",
  GSEMatrix = TRUE,
  getGPL    = FALSE
)

expr_data  <- exprs(gse)
pheno_data <- pData(gse)

# ---------- 1. Coalesce the two disease columns ----------
clean_disease <- function(x) {
  x <- tolower(trimws(x))
  x[x %in% c("alzheimer's disease", "alzheimer", "ad")] <- "AD"
  x[x %in% c("normal", "control", "non-demented")]      <- "Control"
  x
}

d1 <- clean_disease(pheno_data[["disease state:ch1"]])
d2 <- clean_disease(pheno_data[["Disease State:ch1"]])

pheno_data$disease_state <- ifelse(!is.na(d1) & d1 != "NA", d1,
                            ifelse(!is.na(d2) & d2 != "NA", d2, NA))

cat("Coalesced disease_state table:\n")
print(table(pheno_data$disease_state, useNA = "ifany"))

# ---------- 2. Extract and clean brain region ----------
pheno_data$brain_region <- trimws(pheno_data[["Organ Region:ch1"]])

cat("\nBrain region table:\n")
print(table(pheno_data$brain_region, useNA = "ifany"))

cat("\nCross-tab: brain_region x disease_state\n")
print(table(pheno_data$brain_region, pheno_data$disease_state, useNA = "ifany"))

# ---------- 3. Sanity check with description.1 ----------
cat("\ndescription.1 table:\n")
print(table(pheno_data$description.1, useNA = "ifany"))

# ---------- 4. Drop samples with missing disease or region ----------
keep <- !is.na(pheno_data$disease_state) &
        !is.na(pheno_data$brain_region) &
        pheno_data$disease_state %in% c("AD", "Control")

cat("\nSamples kept after filtering:", sum(keep), "of", nrow(pheno_data), "\n")
print(table(pheno_data$disease_state[keep],
            pheno_data$brain_region[keep]))

expr_filt  <- expr_data[,  keep]
pheno_filt <- pheno_data[keep, ]

# ---------- 5. Save for next chunk ----------
dir.create("outputs", showWarnings = FALSE)
saveRDS(list(expr = expr_filt, pheno = pheno_filt),
        file = "outputs/02_gse5281_clean.rds")

cat("\nSaved cleaned objects to outputs/02_gse5281_clean.rds\n")