# =============================================================================
# MULTI-BRAIN-REGION MENDELIAN RANDOMIZATION (All 13 GTEx v8 Brain Tissues)
# =============================================================================
library(TwoSampleMR)
library(data.table)
library(ggplot2)

# =============================================================================
# CONFIGURATION
# =============================================================================
EQTL_DIR   <- "D:/Alzheimer/data/GTEx_Analysis_v8_eQTL"
GWAS_FILE  <- "D:/Alzheimer/data/GCST90027158_buildGRCh38.tsv"
OUTPUT_DIR <- "D:/Alzheimer/outputs/MR_All_Brain_Regions"

if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

# All 5 consensus hub genes + 4 structural/docking targets
GENE_MAP <- list(
  "PPEF1"   = "ENSG00000086717",
  "ZFP36L1" = "ENSG00000185650",
  "ITPKB"   = "ENSG00000143772",
  "NRN1"    = "ENSG00000112639",
  "CA10"    = "ENSG00000154975",
  "CASP6"   = "ENSG00000138794",
  "NSUN6"   = "ENSG00000241058",
  "SOX9"    = "ENSG00000125398",
  "ZAK"     = "ENSG00000091436"
)

# =============================================================================
# 1. SCAN ALL 13 GTEx BRAIN TISSUES FOR eQTL INSTRUMENTS
# =============================================================================
brain_files <- list.files(EQTL_DIR, pattern = "^Brain_.*\\.v8\\.signif_variant_gene_pairs\\.txt\\.gz$", full.names = TRUE)
cat("Found", length(brain_files), "GTEx Brain tissue files.\n")

eqtl_list <- list()
for (f in brain_files) {
  tissue_name <- sub("\\.v8\\.signif_variant_gene_pairs\\.txt\\.gz$", "", basename(f))
  df <- as.data.frame(fread(f))
  df$gene_id_clean <- sub("\\..*", "", df$gene_id)
  df <- df[df$gene_id_clean %in% unlist(GENE_MAP), ]
  if (nrow(df) > 0) {
    df$tissue <- tissue_name
    eqtl_list[[tissue_name]] <- df
    cat("  ->", tissue_name, ": found", nrow(df), "eQTL rows\n")
  }
}

if (length(eqtl_list) == 0) stop("No significant eQTLs found across any of the 13 brain tissues.")
eqtl_all <- do.call(rbind, eqtl_list)

# Parse GTEx variant_id (chr1_12345_REF_ALT_b38)
parts <- strsplit(eqtl_all$variant_id, "_")
eqtl_all$chr           <- sub("^chr", "", sapply(parts, `[`, 1))
eqtl_all$pos           <- as.numeric(sapply(parts, `[`, 2))
eqtl_all$other_allele  <- toupper(sapply(parts, `[`, 3))
eqtl_all$effect_allele <- toupper(sapply(parts, `[`, 4))
eqtl_all$coord_id      <- paste0(eqtl_all$chr, ":", eqtl_all$pos)

# =============================================================================
# 2. LOAD & FILTER BELLENGUEZ 2022 GWAS DATA
# =============================================================================
cat("\nLoading Bellenguez 2022 GWAS...\n")
gwas_data <- as.data.frame(fread(GWAS_FILE))

chr_col  <- if ("chromosome" %in% names(gwas_data)) "chromosome" else "CHR"
pos_col  <- if ("base_pair_location" %in% names(gwas_data)) "base_pair_location" else "BP"
beta_col <- if ("beta" %in% names(gwas_data)) "beta" else "BETA"
se_col   <- if ("standard_error" %in% names(gwas_data)) "standard_error" else "SE"
ea_col   <- if ("effect_allele" %in% names(gwas_data)) "effect_allele" else "EA"
oa_col   <- if ("other_allele" %in% names(gwas_data)) "other_allele" else "NEA"
eaf_col  <- if ("effect_allele_frequency" %in% names(gwas_data)) "effect_allele_frequency" else "EAF"
pval_col <- if ("p_value" %in% names(gwas_data)) "p_value" else "P"

gwas_data$coord_id <- paste0(sub("^chr", "", gwas_data[[chr_col]]), ":", gwas_data[[pos_col]])
gwas_sub <- gwas_data[gwas_data$coord_id %in% eqtl_all$coord_id, ]
rm(gwas_data); gc()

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
# 3. RUN MR PER GENE × BRAIN TISSUE PAIR
# =============================================================================
all_results <- list()

for (gene_name in names(GENE_MAP)) {
  ensembl_id <- GENE_MAP[[gene_name]]
  sub_gene <- eqtl_all[eqtl_all$gene_id_clean == ensembl_id, ]
  
  if (nrow(sub_gene) == 0) {
    cat("\n[", gene_name, "] -> 0 significant eQTLs across all 13 GTEx brain tissues.\n", sep = "")
    next
  }
  
  for (tiss in unique(sub_gene$tissue)) {
    gene_eqtl <- sub_gene[sub_gene$tissue == tiss & sub_gene$maf > 0.01, ]
    gene_eqtl <- gene_eqtl[order(gene_eqtl$pval_nominal), ]
    gene_eqtl <- gene_eqtl[!duplicated(gene_eqtl$coord_id), ]
    gene_eqtl <- prune_by_distance(gene_eqtl, window_bp = 500000)
    
    if (nrow(gene_eqtl) == 0) next
    
    exposure_dat <- format_data(
      gene_eqtl, type = "exposure", snp_col = "coord_id",
      beta_col = "slope", se_col = "slope_se",
      effect_allele_col = "effect_allele", other_allele_col = "other_allele",
      eaf_col = "maf", pval_col = "pval_nominal"
    )
    
    matched <- gwas_sub[gwas_sub$coord_id %in% exposure_dat$SNP, ]
    if (nrow(matched) == 0) {
      cat("\n[", gene_name, " | ", tiss, "] -> ", nrow(gene_eqtl), " SNP(s) found, but 0 matched in Bellenguez GWAS (e.g., Chr X).\n", sep = "")
      next
    }
    
    outcome_dat <- format_data(
      matched, type = "outcome", snp_col = "coord_id",
      beta_col = beta_col, se_col = se_col,
      effect_allele_col = ea_col, other_allele_col = oa_col,
      eaf_col = eaf_col, pval_col = pval_col
    )
    
    dat <- harmonise_data(exposure_dat, outcome_dat, action = 2)
    dat <- dat[dat$mr_keep == TRUE, ]
    n_snps <- nrow(dat)
    if (n_snps == 0) next
    
    methods_to_use <- if (n_snps == 1) c("mr_wald_ratio") else if (n_snps == 2) c("mr_ivw") else c("mr_ivw", "mr_egger_regression", "mr_weighted_median")
    
    res <- mr(dat, method_list = methods_to_use)
    res <- generate_odds_ratios(res)
    res$gene <- gene_name
    res$tissue <- tiss
    all_results[[paste0(gene_name, "_", tiss)]] <- res
    
    cat("\n=== ", gene_name, " in ", tiss, " (n_SNP = ", n_snps, ") ===\n", sep = "")
    print(res[, c("gene", "tissue", "method", "nsnp", "b", "pval", "or", "or_lci95", "or_uci95")])
  }
}

if (length(all_results) > 0) {
  combined <- do.call(rbind, all_results)
  write.csv(combined, file.path(OUTPUT_DIR, "MR_All_13_Brains_results.csv"), row.names = FALSE)
  cat("\n=== COMPLETE! Results saved to:", file.path(OUTPUT_DIR, "MR_All_13_Brains_results.csv"), "===\n")
} else {
  cat("\n=== No harmonized SNPs found across any gene-tissue pair. ===\n")
}
