# =============================================================================
# MENDELIAN RANDOMIZATION VIA OPENGWAS API
# Testing Causality for Top-5 Consensus Genes
# =============================================================================
library(TwoSampleMR)
library(ggplot2)

# Configuration
OUTPUT_DIR <- "D:/Alzheimer/outputs/MR_Analysis"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

# Alzheimer's GWAS (Bellenguez 2022)
AD_GWAS_ID <- "ieu-b-2"

# Top-5 Consensus Genes (from 7-model RRF)
# Using eQTLGen Blood eQTLs via OpenGWAS IDs
GENE_MAP <- list(
  "PPEF1"   = "eqtl-a-ENSG00000086717",
  "ZFP36L1" = "eqtl-a-ENSG00000185650",
  "ITPKB"   = "eqtl-a-ENSG00000143772",
  "NRN1"    = "eqtl-a-ENSG00000112639",
  "CA10"    = "eqtl-a-ENSG00000154975"
)

all_results <- list()

for (gene_name in names(GENE_MAP)) {
  cat("\n====================================================\n")
  cat("Analyzing:", gene_name, "\n")
  cat("====================================================\n")
  
  # --- 1. Pull eQTLs for this gene ---
  exposure_dat <- tryCatch({
    extract_instruments(
      outcomes = GENE_MAP[[gene_name]],
      p1 = 5e-08,       # Genome-wide significance
      clump = TRUE,     # Remove linked SNPs
      r2 = 0.001,       # LD threshold
      kb = 10000        # Clumping window
    )
  }, error = function(e) {
    cat("  -> Error pulling eQTLs:", conditionMessage(e), "\n")
    return(NULL)
  })
  
  if (is.null(exposure_dat) || nrow(exposure_dat) < 3) {
    cat("  -> Not enough SNPs (found:", ifelse(is.null(exposure_dat), 0, nrow(exposure_dat)), "). Skipping.\n")
    next
  }
  
  cat("  -> Valid eQTL SNPs found:", nrow(exposure_dat), "\n")
  
  # --- 2. Pull GWAS outcome ---
  outcome_dat <- tryCatch({
    extract_outcome_data(snps = exposure_dat$SNP, outcomes = AD_GWAS_ID)
  }, error = function(e) {
    cat("  -> Error pulling GWAS:", conditionMessage(e), "\n")
    return(NULL)
  })
  
  if (is.null(outcome_dat) || nrow(outcome_dat) == 0) {
    cat("  -> No matching GWAS data. Skipping.\n")
    next
  }
  
  # --- 3. Harmonize ---
  dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
  dat <- dat[dat$mr_keep == TRUE, ]
  
  if (nrow(dat) < 3) {
    cat("  -> Not enough harmonized SNPs. Skipping.\n")
    next
  }
  
  # --- 4. Run MR ---
  res <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
  res$gene <- gene_name
  all_results[[gene_name]] <- res
  print(res)
  
  # --- 5. Pleiotropy test ---
  pleio <- mr_pleiotropy_test(dat)
  cat("  MR-Egger Intercept p-value:", pleio$pval, "\n")
  if (pleio$pval < 0.05) {
    cat("  WARNING: Significant pleiotropy. Interpret IVW cautiously.\n")
  }
  
  # --- 6. Save scatter plot ---
  p1 <- mr_scatter_plot(res, dat)
  ggsave(file.path(OUTPUT_DIR, paste0(gene_name, "_MR_scatter.png")),
         p1[[1]], width = 6, height = 5, dpi = 300)
}

# Save combined results
if (length(all_results) > 0) {
  combined <- do.call(rbind, all_results)
  write.csv(combined, file.path(OUTPUT_DIR, "MR_results.csv"), row.names = FALSE)
  cat("\n=== MR Analysis Complete. Results saved to:", OUTPUT_DIR, "===\n")
} else {
  cat("\n=== No genes passed. Check data paths and token. ===\n")
}