# =============================================================================
# MENDELIAN RANDOMIZATION - BRAIN CORTEX (GTEx v8 + Bellenguez 2022 GWAS)
# =============================================================================
library(TwoSampleMR)
library(data.table)
library(ggplot2)

# =============================================================================
# CONFIGURATION
# =============================================================================
EQTL_FILE  <- "D:/Alzheimer/data/GTEx_Analysis_v8_eQTL/Brain_Cortex.v8.signif_variant_gene_pairs.txt.gz"
GWAS_FILE  <- "D:/Alzheimer/data/GCST90027158_buildGRCh38.tsv"
OUTPUT_DIR <- "D:/Alzheimer/outputs/MR_Analysis_BrainCortex"

if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

# Top-5 consensus genes
GENE_MAP <- list(
  "PPEF1"   = "ENSG00000086717",
  "ZFP36L1" = "ENSG00000185650",
  "ITPKB"   = "ENSG00000143772",
  "NRN1"    = "ENSG00000112639",
  "CA10"    = "ENSG00000154975"
)

# =============================================================================
# 1. LOAD & PREPARE GTEx BRAIN CORTEX eQTL DATA (EXPOSURE)
# =============================================================================
cat("Loading GTEx Brain Cortex eQTLs...\n")
eqtl_data <- as.data.frame(fread(EQTL_FILE))

# Clean Ensembl IDs
eqtl_data$gene_id_clean <- sub("\\..*", "", eqtl_data$gene_id)
eqtl_data <- eqtl_data[eqtl_data$gene_id_clean %in% unlist(GENE_MAP), ]

# Parse GTEx variant_id (chr1_12345_REF_ALT_b38)
parts <- strsplit(eqtl_data$variant_id, "_")
eqtl_data$chr           <- sub("^chr", "", sapply(parts, `[`, 1))
eqtl_data$pos           <- as.numeric(sapply(parts, `[`, 2))
eqtl_data$other_allele  <- toupper(sapply(parts, `[`, 3))
eqtl_data$effect_allele <- toupper(sapply(parts, `[`, 4))
eqtl_data$coord_id      <- paste0(eqtl_data$chr, ":", eqtl_data$pos)

# =============================================================================
# 2. LOAD & PREPARE BELLENGUEZ 2022 GWAS DATA (OUTCOME)
# =============================================================================
cat("Loading Bellenguez 2022 GWAS...\n")
gwas_data <- as.data.frame(fread(GWAS_FILE))

# Detect column names dynamically
chr_col  <- if ("chromosome" %in% names(gwas_data)) "chromosome" else "CHR"
pos_col  <- if ("base_pair_location" %in% names(gwas_data)) "base_pair_location" else "BP"
beta_col <- if ("beta" %in% names(gwas_data)) "beta" else "BETA"
se_col   <- if ("standard_error" %in% names(gwas_data)) "standard_error" else "SE"
ea_col   <- if ("effect_allele" %in% names(gwas_data)) "effect_allele" else "EA"
oa_col   <- if ("other_allele" %in% names(gwas_data)) "other_allele" else "NEA"
eaf_col  <- if ("effect_allele_frequency" %in% names(gwas_data)) "effect_allele_frequency" else "EAF"
pval_col <- if ("p_value" %in% names(gwas_data)) "p_value" else "P"

gwas_data$coord_id <- paste0(sub("^chr", "", gwas_data[[chr_col]]), ":", gwas_data[[pos_col]])

# Filter GWAS to matching coordinates to save memory
gwas_sub <- gwas_data[gwas_data$coord_id %in% eqtl_data$coord_id, ]
rm(gwas_data); gc()

# Helper function: distance-based LD pruning (keeps lead SNP per 500 kb locus)
prune_by_distance <- function(df, window_bp = 500000) {
  df <- df[order(df$pval_nominal), ]
  keep <- logical(nrow(df))
  for (i in seq_len(nrow(df))) {
    if (i == 1) {
      keep[i] <- TRUE
    } else {
      kept_df <- df[keep, ]
      same_chr <- kept_df$chr == df$chr[i]
      if (!any(same_chr) || all(abs(kept_df$pos[same_chr] - df$pos[i]) > window_bp)) {
        keep[i] <- TRUE
      }
    }
  }
  return(df[keep, ])
}

# =============================================================================
# 3. RUN MR FOR EACH GENE (SUPPORTS 1, 2, OR 3+ SNPs)
# =============================================================================
all_results <- list()

for (gene_name in names(GENE_MAP)) {
  ensembl_id <- GENE_MAP[[gene_name]]
  cat("\n====================================================\n")
  cat("Analyzing:", gene_name, "(", ensembl_id, ")\n")
  cat("====================================================\n")
  
  gene_eqtl <- eqtl_data[eqtl_data$gene_id_clean == ensembl_id, ]
  cat("  -> Raw significant eQTL rows in Brain Cortex:", nrow(gene_eqtl), "\n")
  
  if (nrow(gene_eqtl) == 0) {
    cat("  -> No significant eQTLs in GTEx Brain Cortex. Skipping.\n")
    next
  }
  
  # Filter by MAF > 0.01 and prune correlated SNPs within 500 kb
  gene_eqtl <- gene_eqtl[gene_eqtl$maf > 0.01, ]
  gene_eqtl <- gene_eqtl[order(gene_eqtl$pval_nominal), ]
  gene_eqtl <- gene_eqtl[!duplicated(gene_eqtl$coord_id), ]
  gene_eqtl <- prune_by_distance(gene_eqtl, window_bp = 500000)
  
  cat("  -> Independent lead SNPs after LD pruning:", nrow(gene_eqtl), "\n")
  
  if (nrow(gene_eqtl) == 0) next
  
  # Format exposure
  exposure_dat <- format_data(
    gene_eqtl, type = "exposure", snp_col = "coord_id",
    beta_col = "slope", se_col = "slope_se",
    effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    eaf_col = "maf", pval_col = "pval_nominal"
  )
  
  # Match outcome
  matched <- gwas_sub[gwas_sub$coord_id %in% exposure_dat$SNP, ]
  if (nrow(matched) == 0) {
    cat("  -> No matching SNPs found in Bellenguez GWAS. Skipping.\n")
    next
  }
  
  # Format outcome
  outcome_dat <- format_data(
    matched, type = "outcome", snp_col = "coord_id",
    beta_col = beta_col, se_col = se_col,
    effect_allele_col = ea_col, other_allele_col = oa_col,
    eaf_col = eaf_col, pval_col = pval_col
  )
  
  # Harmonize alleles
  dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
  dat <- dat[dat$mr_keep == TRUE, ]
  n_snps <- nrow(dat)
  cat("  -> Harmonized SNPs ready for MR:", n_snps, "\n")
  
  if (n_snps == 0) {
    cat("  -> 0 SNPs remained after harmonization. Skipping.\n")
    next
  }
  
  # Choose appropriate MR methods based on SNP count
  if (n_snps == 1) {
    methods_to_use <- c("mr_wald_ratio")
  } else if (n_snps == 2) {
    methods_to_use <- c("mr_ivw")
  } else {
    methods_to_use <- c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
  }
  
  # Run MR and compute Odds Ratios (OR) + 95% CI
  res <- mr(dat, method_list = methods_to_use)
  res <- generate_odds_ratios(res)
  res$gene <- gene_name
  all_results[[gene_name]] <- res
  
  print(res[, c("gene", "method", "nsnp", "b", "se", "pval", "or", "or_lci95", "or_uci95")])
  
  # Run pleiotropy & scatter plot only when >= 3 SNPs exist
  if (n_snps >= 3) {
    pleio <- mr_pleiotropy_test(dat)
    cat("  -> MR-Egger Intercept p-value:", pleio$pval, "\n")
    
    p1 <- mr_scatter_plot(res, dat)
    ggsave(file.path(OUTPUT_DIR, paste0(gene_name, "_BrainCortex_MR_scatter.png")),
           p1[[1]], width = 6, height = 5, dpi = 300)
  }
}

# =============================================================================
# 4. SAVE COMBINED SUMMARY TABLE
# =============================================================================
if (length(all_results) > 0) {
  combined <- do.call(rbind, all_results)
  write.csv(combined, file.path(OUTPUT_DIR, "MR_BrainCortex_results.csv"), row.names = FALSE)
  cat("\n=== BRAIN CORTEX MR COMPLETE. Results saved to:", OUTPUT_DIR, "===\n")
} else {
  cat("\n=== No harmonized SNPs found across any gene in Brain Cortex. ===\n")
}
