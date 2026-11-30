# # =============================================================================
# # MENDELIAN RANDOMIZATION - ALZHEIMER'S GENE ANALYSIS (FIXED)
# # =============================================================================
# library(TwoSampleMR)
# library(data.table)
# library(ggplot2)

# # =============================================================================
# # CONFIGURATION
# # =============================================================================
# EQTL_FILE  <- "D:/Alzheimer/data/GTEx_Analysis_v8_eQTL/Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz"
# GWAS_FILE  <- "D:/Alzheimer/data/GCST90027158_buildGRCh38.tsv"
# OUTPUT_DIR <- "D:/Alzheimer/biolysisv2/outputs"

# if (!dir.exists(OUTPUT_DIR)) {
#   dir.create(OUTPUT_DIR, recursive = TRUE)
# }

# GENE_MAP <- list(
#   "PPEF1"   = "ENSG00000086717",
#   "ITPKB"   = "ENSG00000143772",
#   "GFAP"    = "ENSG00000131095",
#   "ZFP36L1" = "ENSG00000185650",
#   "NRN1"    = "ENSG00000112639"
# )

# # =============================================================================
# # 1. READ & PREPARE eQTL DATA
# # =============================================================================
# cat("Loading Brain Cortex eQTL data...\n")
# eqtl_data <- as.data.frame(fread(EQTL_FILE))
# eqtl_data$gene_id_clean <- sub("\\..*", "", eqtl_data$gene_id)
# eqtl_data <- eqtl_data[eqtl_data$gene_id_clean %in% unlist(GENE_MAP), ]

# # Parse GTEx variant_id
# variant_parts <- strsplit(eqtl_data$variant_id, "_")
# eqtl_data$chr           <- sub("^chr", "", sapply(variant_parts, `[`, 1))
# eqtl_data$pos           <- as.numeric(sapply(variant_parts, `[`, 2))
# eqtl_data$other_allele  <- toupper(sapply(variant_parts, `[`, 3))
# eqtl_data$effect_allele <- toupper(sapply(variant_parts, `[`, 4))
# eqtl_data$coord_id      <- paste0(eqtl_data$chr, ":", eqtl_data$pos)

# # =============================================================================
# # 2. READ GWAS DATA
# # =============================================================================
# cat("Loading Bellenguez 2022 GWAS data...\n")
# gwas_data <- as.data.frame(fread(GWAS_FILE))
# chr_col <- if ("chromosome" %in% names(gwas_data)) "chromosome" else "CHR"
# pos_col <- if ("base_pair_location" %in% names(gwas_data)) "base_pair_location" else "BP"
# gwas_data$coord_id <- paste0(sub("^chr", "", gwas_data[[chr_col]]), ":", gwas_data[[pos_col]])

# gwas_sub <- gwas_data[gwas_data$coord_id %in% eqtl_data$coord_id, ]
# rm(gwas_data); gc()

# # =============================================================================
# # 3. LOOP THROUGH GENES
# # =============================================================================
# all_results <- list()

# for (gene_name in names(GENE_MAP)) {
#   ensembl_id <- GENE_MAP[[gene_name]]
#   cat("\n====================================================\n")
#   cat("Analyzing:", gene_name, "(", ensembl_id, ")\n")
#   cat("====================================================\n")
  
#   gene_eqtl <- eqtl_data[eqtl_data$gene_id_clean == ensembl_id, ]
  
#   if (nrow(gene_eqtl) == 0) {
#     cat("  -> No eQTLs found at all. Skipping.\n")
#     next
#   }
  
#   # FIX 1: Relax threshold to 1e-05 (Standard for Brain eQTLs in MR)
#   gene_eqtl <- gene_eqtl[gene_eqtl$pval_nominal < 1e-05 & gene_eqtl$maf > 0.01, ]
  
#   # Remove duplicates keeping lowest p-value
#   gene_eqtl <- gene_eqtl[order(gene_eqtl$pval_nominal), ]
#   gene_eqtl <- gene_eqtl[!duplicated(gene_eqtl$coord_id), ]
  
#   if (nrow(gene_eqtl) < 3) {
#     cat("  -> Not enough SNPs even at relaxed threshold (found:", nrow(gene_eqtl), "). Skipping.\n")
#     next
#   }
  
#   # Format exposure
#   exposure_dat <- format_data(
#     gene_eqtl,
#     type = "exposure",
#     snp_col = "coord_id",
#     beta_col = "slope",
#     se_col = "slope_se",
#     effect_allele_col = "effect_allele",
#     other_allele_col = "other_allele",
#     eaf_col = "maf",
#     pval_col = "pval_nominal"
#   )
  
#   matched_gwas <- gwas_sub[gwas_sub$coord_id %in% exposure_dat$SNP, ]
  
#   if (nrow(matched_gwas) == 0) {
#     cat("  -> No matching SNPs in GWAS. Skipping.\n")
#     next
#   }
  
#   # Format outcome
#   outcome_dat <- format_data(
#     matched_gwas,
#     type = "outcome",
#     snp_col = "coord_id",
#     beta_col = "beta",
#     se_col = "standard_error",
#     effect_allele_col = "effect_allele",
#     other_allele_col = "other_allele",
#     eaf_col = "effect_allele_frequency",
#     pval_col = "p_value"
#   )
  
#   # FIX 2: Perform LD Clumping (Required for valid MR to remove linked SNPs)
#   # Note: clump_data requires internet access to the MRC IEU server. 
#   # If it fails, we will skip clumping for this run.
#   tryCatch({
#     dat_clumped <- clump_data(dat, clump_r2 = 0.001, clump_kb = 10000, pop = "EUR")
#     cat("  -> LD Clumping successful. SNPs retained:", nrow(dat_clumped), "\n")
#   }, error = function(e) {
#     cat("  -> WARNING: LD clumping failed (no internet?). Proceeding without clumping.\n")
#     dat_clumped <- dat
#   })
  
#   # Harmonize
#   dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
#   dat <- dat[dat$mr_keep == TRUE, ]
  
#   if (nrow(dat) < 3) {
#     cat("  -> Not enough harmonized SNPs. Skipping.\n")
#     next
#   }
  
#   # Run MR
#   res <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
#   res$gene <- gene_name
#   all_results[[gene_name]] <- res
#   print(res)
  
#   # Pleiotropy
#   pleio <- mr_pleiotropy_test(dat)
#   cat("  MR-Egger Intercept P-value:", pleio$pval, "\n")
  
#   # Scatter plot
#   p1 <- mr_scatter_plot(res, dat)
#   plot_file <- file.path(OUTPUT_DIR, paste0(gene_name, "_MR_scatter.png"))
#   ggsave(plot_file, p1[[1]], width = 6, height = 5, dpi = 300)
# }

# if (length(all_results) > 0) {
#   combined_df <- do.call(rbind, all_results)
#   write.csv(combined_df, file.path(OUTPUT_DIR, "MR_summary_results.csv"), row.names = FALSE)
#   cat("\nSaved combined MR results table.\n")
# }



# =============================================================================
# MENDELIAN RANDOMIZATION - USING OPENGWAS BLOOD eQTLs (No Download Needed)
# =============================================================================
library(TwoSampleMR)
library(ggplot2)

OUTPUT_DIR <- "D:/Alzheimer/biolysisv2/outputs"
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

# Mapping of genes to their eQTLGen GWAS IDs in OpenGWAS
# These IDs are pre-computed for the eQTLGen blood dataset
EQTL_IDS <- list(
  "PPEF1"   = "eqtl-a-ENSG00000086717",
  "ITPKB"   = "eqtl-a-ENSG00000143772",
  "GFAP"    = "eqtl-a-ENSG00000131095",
  "ZFP36L1" = "eqtl-a-ENSG00000185650",
  "NRN1"    = "eqtl-a-ENSG00000112639"
)

# Alzheimer's GWAS (Bellenguez 2022)
AD_GWAS_ID <- "ieu-b-2"

all_results <- list()

for (gene_name in names(EQTL_IDS)) {
  cat("\n====================================================\n")
  cat("Analyzing:", gene_name, "\n")
  cat("====================================================\n")
  
  # Step 1: Pull eQTLs automatically from OpenGWAS
  exposure_dat <- tryCatch({
    extract_instruments(
      outcomes = EQTL_IDS[[gene_name]],
      p1 = 5e-08,
      clump = TRUE,
      r2 = 0.001,
      kb = 10000
    )
  }, error = function(e) {
    cat("  -> Error pulling eQTLs:", conditionMessage(e), "\n")
    return(NULL)
  })
  
  if (is.null(exposure_dat) || nrow(exposure_dat) < 3) {
    cat("  -> Not enough SNPs (found:", ifelse(is.null(exposure_dat), 0, nrow(exposure_dat)), "). Skipping.\n")
    next
  }
  
  cat("  -> eQTLs found:", nrow(exposure_dat), "\n")
  
  # Step 2: Pull GWAS outcome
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
  
  # Step 3: Harmonize
  dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
  dat <- dat[dat$mr_keep == TRUE, ]
  
  if (nrow(dat) < 3) {
    cat("  -> Not enough harmonized SNPs. Skipping.\n")
    next
  }
  
  # Step 4: Run MR
  res <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
  res$gene <- gene_name
  all_results[[gene_name]] <- res
  
  print(res)
  
  # Pleiotropy
  pleio <- mr_pleiotropy_test(dat)
  cat("  MR-Egger Intercept P-value:", pleio$pval, "\n")
  
  # Save scatter plot
  p1 <- mr_scatter_plot(res, dat)
  ggsave(file.path(OUTPUT_DIR, paste0(gene_name, "_MR_scatter.png")), 
         p1[[1]], width = 6, height = 5, dpi = 300)
}

# Save summary
if (length(all_results) > 0) {
  combined_df <- do.call(rbind, all_results)
  write.csv(combined_df, file.path(OUTPUT_DIR, "MR_summary_results.csv"), row.names = FALSE)
  cat("\n=== MR Analysis Complete. Results saved to:", OUTPUT_DIR, "===\n")
} else {
  cat("\n=== No genes passed filtering. Check your data. ===\n")
}