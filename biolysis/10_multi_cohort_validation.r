# =============================================================
# Script: biolysis/10_multi_cohort_validation.r
# Purpose: Validate 12 top candidates in 11 other AD GEO series
# Input : outputs/09_top15_candidates.csv
#         data/matrix/*_series_matrix.txt
#         data/gpl/GPL*.{annot,soft,annotation.csv}
# Output: outputs/10_multi_cohort_validation.csv
#         outputs/10_validation_summary.csv
#         outputs/plots/10_validation_heatmap.png
# =============================================================

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(data.table); library(ggplot2); library(dplyr); library(tidyr)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
DATA_DIR   <- file.path(SCRIPT_DIR, "..", "data", "matrix")
GPL_DIR    <- file.path(SCRIPT_DIR, "..", "data", "gpl")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------- Candidates ----------
cand <- read.csv(file.path(OUT_DIR, "09_top15_candidates.csv"))
cand_genes <- cand$gene
cat("Candidates to validate (", length(cand_genes), "):",
    paste(cand_genes, collapse = ", "), "\n\n")

# ---------- Which datasets? skip GSE5281 (discovery) + GSE1297 (done) ----------
all_files <- list.files(DATA_DIR, pattern = "_series_matrix\\.txt$", full.names = TRUE)
all_gses  <- sub("_series_matrix\\.txt$", "", basename(all_files))
skip_gses <- c("GSE5281", "GSE1297")
targets   <- setdiff(all_gses, skip_gses)
cat("Datasets to validate:", length(targets), "\n  ",
    paste(targets, collapse = ", "), "\n\n")

# ---------- Helper functions ----------
clean_str <- function(x) gsub("\\s+", " ", trimws(gsub("\u00a0", " ", as.character(x))))

read_gpl <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  if (any(grepl("!platform_table_begin", lines))) {
    s <- grep("!platform_table_begin", lines)+1
    e <- grep("!platform_table_end",   lines)-1
    lines <- lines[s:e]
  } else {
    s <- grep("^ID\t", lines)[1]
    if (!is.na(s)) lines <- lines[s:length(lines)]
  }
  fread(text = lines, sep = "\t", header = TRUE,
        data.table = FALSE, quote = "", showProgress = FALSE)
}

find_gpl_file <- function(gpl_id) {
  cands <- c(paste0(gpl_id, ".annot.gz"), paste0(gpl_id, ".annot"),
             paste0(gpl_id, ".soft.gz"),  paste0(gpl_id, ".soft"),
             paste0(gpl_id, ".annotation.csv"),
             paste0(gpl_id, ".txt.gz"),   paste0(gpl_id, ".txt"))
  for (f in cands) {
    p <- file.path(GPL_DIR, f)
    if (file.exists(p)) return(p)
  }
  NULL
}

# Robust disease column finder
find_disease_col <- function(pd) {
  for (col in colnames(pd)) {
    v <- tolower(clean_str(pd[[col]]))
    has_ad   <- grepl("alzheimer|\\bad\\b|affected", v)
    has_ctrl <- grepl("^normal$|control|non[- ]?dement|unaffected", v)
    if (sum(has_ad) >= 5 && sum(has_ctrl) >= 5 &&
        sum(has_ad | has_ctrl) >= 0.8 * nrow(pd)) {
      out <- rep(NA_character_, length(v))
      out[has_ad]   <- "AD"
      out[has_ctrl] <- "Control"
      return(list(col = col, labels = out))
    }
  }
  NULL
}

# ---------- Main loop ----------
results <- list()
summary_rows <- list()

for (gse_id in targets) {
  cat("==========================================================\n")
  cat("Processing", gse_id, "...\n")
  
  mat_file <- file.path(DATA_DIR, paste0(gse_id, "_series_matrix.txt"))
  
  res <- tryCatch({
    gse <- getGEO(filename = mat_file, GSEMatrix = TRUE, getGPL = FALSE)
    expr  <- exprs(gse)
    pheno <- pData(gse)
    cat("  Raw:", nrow(expr), "probes x", ncol(expr), "samples\n")
    
    # Disease labels
    det <- find_disease_col(pheno)
    if (is.null(det)) stop("no usable disease column")
    pheno$disease_state <- det$labels
    keep <- !is.na(pheno$disease_state)
    if (sum(keep) < 10) stop("too few labelled samples")
    expr  <- expr[,  keep, drop = FALSE]
    pheno <- pheno[keep, , drop = FALSE]
    cat("  Disease col:", det$col, " ->",
        paste(names(table(pheno$disease_state)),
              table(pheno$disease_state), sep = "=", collapse = " "), "\n")
    
    # Log2
    if (max(expr, na.rm = TRUE) > 100) expr <- log2(expr + 1)
    
    # GPL mapping
    gpl_id <- as.character(pheno$platform_id[1])
    gpl_f  <- find_gpl_file(gpl_id)
    if (is.null(gpl_f)) stop(paste("no GPL file for", gpl_id))
    gpl <- read_gpl(gpl_f)
    id_col   <- grep("^ID$|^Probe", colnames(gpl), ignore.case = TRUE, value = TRUE)[1]
    sym_col  <- grep("Gene.?symbol|^Symbol$|gene_assignment|ILMN_Gene|Symbol",
                     colnames(gpl), ignore.case = TRUE, value = TRUE)[1]
    if (is.na(id_col) || is.na(sym_col))
      stop(paste("GPL", gpl_id, "missing ID/symbol column"))
    gpl_map <- data.frame(probe_id = gpl[[id_col]], symbol = gpl[[sym_col]],
                          stringsAsFactors = FALSE)
    gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
    gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                       gpl_map$symbol != "" & gpl_map$symbol != "---", ]
    
    # Collapse
    expr_df <- as.data.frame(expr); expr_df$probe_id <- rownames(expr_df)
    expr_df <- merge(gpl_map, expr_df, by = "probe_id")
    if (nrow(expr_df) == 0) stop("probe merge empty")
    expr_df$mean_expr <- rowMeans(expr_df[, colnames(expr)], na.rm = TRUE)
    expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
    expr_df <- expr_df[!duplicated(expr_df$symbol), ]
    expr_g  <- as.matrix(expr_df[, colnames(expr)])
    rownames(expr_g) <- expr_df$symbol
    cat("  Gene matrix:", nrow(expr_g), "genes\n")
    
    # limma
    pheno$disease_state <- factor(pheno$disease_state,
                                  levels = c("Control","AD"))
    design <- model.matrix(~ disease_state, data = pheno)
    fit    <- eBayes(lmFit(expr_g, design))
    tt     <- topTable(fit, coef = "disease_stateAD",
                       number = Inf, sort.by = "P")
    tt$gene <- rownames(tt)
    
    # Extract only our candidates
    tt_sub <- tt[tt$gene %in% cand_genes,
                 c("gene","logFC","AveExpr","t","P.Value","adj.P.Val")]
    tt_sub$dataset <- gse_id
    tt_sub$gpl     <- gpl_id
    tt_sub$n_AD    <- sum(pheno$disease_state == "AD")
    tt_sub$n_CT    <- sum(pheno$disease_state == "Control")
    cat("  Candidates found:", nrow(tt_sub), "/", length(cand_genes), "\n")
    
    results[[gse_id]] <- tt_sub
    list(ok = TRUE, n = nrow(tt_sub))
  }, error = function(e) {
    cat("  SKIPPED:", conditionMessage(e), "\n")
    list(ok = FALSE, msg = conditionMessage(e))
  })
  
  if (!res$ok) {
    summary_rows[[gse_id]] <- data.frame(dataset = gse_id,
                                         status = paste("skipped:", res$msg))
  } else {
    summary_rows[[gse_id]] <- data.frame(dataset = gse_id,
                                         status = paste("ok,", res$n, "candidates"))
  }
}

# ---------- Assemble results ----------
if (length(results) == 0) {
  stop("No datasets successfully processed.")
}
val <- do.call(rbind, results)
rownames(val) <- NULL

# Add discovery logFC for direction comparison
disc <- cand[, c("gene", "logFC_5281")]
val  <- merge(val, disc, by = "gene", all.x = TRUE)
val$same_direction <- sign(val$logFC) == sign(val$logFC_5281)
val$replicated     <- val$same_direction & val$P.Value < 0.05

write.csv(val, file.path(OUT_DIR, "10_multi_cohort_validation.csv"),
          row.names = FALSE)

# ---------- Summary per gene ----------
gene_summary <- val %>%
  group_by(gene) %>%
  summarise(
    n_datasets        = n(),
    n_same_direction  = sum(same_direction, na.rm = TRUE),
    n_nominal_p       = sum(replicated, na.rm = TRUE),
    mean_logFC        = mean(logFC, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_nominal_p), desc(n_same_direction), gene)

write.csv(gene_summary, file.path(OUT_DIR, "10_validation_summary.csv"),
          row.names = FALSE)

cat("\n==========================================================\n")
cat("VALIDATION SUMMARY\n")
cat("==========================================================\n")
print(gene_summary)

# ---------- Dataset-level status ----------
ds_summary <- do.call(rbind, summary_rows)
cat("\nDatasets:\n"); print(ds_summary)

# ---------- Heatmap ----------
cat("\nBuilding heatmap...\n")
plot_df <- val %>%
  mutate(sig_label = ifelse(replicated, "p<0.05",
                     ifelse(same_direction, "dir only", "opposite")))
plot_df$gene <- factor(plot_df$gene, levels = rev(gene_summary$gene))
plot_df$dataset <- factor(plot_df$dataset,
                          levels = names(results))
plot_df$sig_label <- factor(plot_df$sig_label,
                            levels = c("p<0.05","dir only","opposite"))

p_hm <- ggplot(plot_df, aes(x = dataset, y = gene, fill = sig_label)) +
  geom_tile(color = "white", size = 0.5) +
  geom_text(aes(label = ifelse(replicated,
                                sprintf("%.2f", logFC), "")),
            size = 2.5, color = "black") +
  scale_fill_manual(values = c("p<0.05"   = "#1a9850",
                               "dir only" = "#fee08b",
                               "opposite" = "#d73027")) +
  labs(title = "Multi-cohort validation of 12 top AD candidates",
       subtitle = "Green = p<0.05 & same direction; Yellow = direction ok only; Red = opposite",
       x = NULL, y = NULL, fill = "Replication") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

png(file.path(PLOT_DIR, "10_validation_heatmap.png"),
    width = 10*150, height = 6*150, res = 150)
print(p_hm)
dev.off()
cat("  saved: 10_validation_heatmap\n")

# ---------- Bar chart: replication count per gene ----------
p_bar <- ggplot(gene_summary, aes(x = reorder(gene, n_nominal_p),
                                  y = n_nominal_p)) +
  geom_col(fill = "#d73027") +
  geom_text(aes(label = paste0(n_nominal_p, "/", n_datasets)),
            hjust = -0.2, size = 3) +
  coord_flip() +
  labs(title = "Replication count per candidate (p<0.05 & same direction)",
       x = NULL, y = "# datasets validated") +
  theme_bw(base_size = 11)

png(file.path(PLOT_DIR, "10_validation_bar.png"),
    width = 8*150, height = 5*150, res = 150)
print(p_bar)
dev.off()
cat("  saved: 10_validation_bar\n")

cat("\nSaved files:\n")
for (f in c("10_multi_cohort_validation.csv",
            "10_validation_summary.csv",
            "plots/10_validation_heatmap.png",
            "plots/10_validation_bar.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-40s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}



# [Running] Rscript "d:\Alzheimer\biolysis\10_multi_cohort_validation.r"
# Warning messages:
# 1: package 'GEOquery' was built under R version 4.6.1 
# 2: package 'data.table' was built under R version 4.6.2 
# 3: package 'ggplot2' was built under R version 4.6.2 
# 4: package 'dplyr' was built under R version 4.6.2 
# 5: package 'tidyr' was built under R version 4.6.2 
# Candidates to validate ( 15 ): SLC35E1, LOC729966, FAM63A, ZNF160, ATP8B1, MZT2B, TNPO1, NSUN6, ANKRD36, PLGLB1, KIAA0485, CASP6, CDK13, RIOK3, SRRM2 

# Datasets to validate: 11 
#    GSE15222, GSE16759-GPL570, GSE16759-GPL8757, GSE28146, GSE29378, GSE33000, GSE36980, GSE37263, GSE44770, GSE4757, GSE6834 

# ==========================================================
# Processing GSE15222 ...
#   Raw: 24354 probes x 363 samples
#   Disease col: description  -> AD=176 Control=186 
#   Gene matrix: 16742 genes
#   Candidates found: 11 / 15 
# ==========================================================
# Processing GSE16759-GPL570 ...
#   Raw: 54675 probes x 8 samples
#   SKIPPED: no usable disease column 
# ==========================================================
# Processing GSE16759-GPL8757 ...
#   Raw: 940 probes x 8 samples
#   SKIPPED: no usable disease column 
# ==========================================================
# Processing GSE28146 ...
#   Raw: 54675 probes x 30 samples
#   Disease col: description  -> AD=22 Control=8 
#   Gene matrix: 22880 genes
#   Candidates found: 15 / 15 
# ==========================================================
# Processing GSE29378 ...
#   Raw: 48803 probes x 63 samples
#   Disease col: title  -> AD=31 Control=32 
#   Gene matrix: 19609 genes
#   Candidates found: 13 / 15 
# ==========================================================
# Processing GSE33000 ...
#   Raw: 39280 probes x 624 samples
#   SKIPPED: no usable disease column 
# ==========================================================
# Processing GSE36980 ...
#   Raw: 33297 probes x 80 samples
#   SKIPPED: no usable disease column 
# ==========================================================
# Processing GSE37263 ...
#   Raw: 22011 probes x 16 samples
#   Disease col: source_name_ch1  -> AD=8 Control=8 
#   Gene matrix: 17426 genes
#   SKIPPED: replacement has 1 row, data has 0 
# ==========================================================
# Processing GSE44770 ...
#   Raw: 39280 probes x 230 samples
#   SKIPPED: no usable disease column 
# ==========================================================
# Processing GSE4757 ...
#   Raw: 54675 probes x 20 samples
#   SKIPPED: no usable disease column 
# ==========================================================
# Processing GSE6834 ...
#   Raw: 8688 probes x 60 samples
#   Disease col: title  -> AD=20 Control=30 
#   Gene matrix: 287 genes
#   SKIPPED: replacement has 1 row, data has 0 
# Warning messages:
# 1: In doTryCatch(return(expr), name, parentenv, handler) : NaNs produced
# 2: Partial NA coefficients for 1 probe(s) 
# 3: Partial NA coefficients for 1 probe(s) 

# ==========================================================
# VALIDATION SUMMARY
# ==========================================================
# # A tibble: 15 × 5
#    gene      n_datasets n_same_direction n_nominal_p mean_logFC
#    <chr>          <int>            <int>       <int>      <dbl>
#  1 SLC35E1            3                3           2     0.456 
#  2 SRRM2              3                3           2     0.360 
#  3 TNPO1              3                3           2     0.351 
#  4 ATP8B1             3                3           1     0.186 
#  5 CDK13              3                3           1     0.203 
#  6 FAM63A             3                3           1     0.394 
#  7 ZNF160             3                3           1     0.343 
#  8 LOC729966          2                2           1     0.193 
#  9 MZT2B              3                2           1     0.309 
# 10 NSUN6              3                1           1     0.265 
# 11 RIOK3              3                2           0     0.0499
# 12 CASP6              3                1           0     0.0772
# 13 KIAA0485           1                1           0     0.105 
# 14 PLGLB1             2                1           0     0.0273
# 15 ANKRD36            1                0           0    -0.360 

# Datasets:
#                           dataset                                     status
# GSE15222                 GSE15222                          ok, 11 candidates
# GSE16759-GPL570   GSE16759-GPL570          skipped: no usable disease column
# GSE16759-GPL8757 GSE16759-GPL8757          skipped: no usable disease column
# GSE28146                 GSE28146                          ok, 15 candidates
# GSE29378                 GSE29378                          ok, 13 candidates
# GSE33000                 GSE33000          skipped: no usable disease column
# GSE36980                 GSE36980          skipped: no usable disease column
# GSE37263                 GSE37263 skipped: replacement has 1 row, data has 0
# GSE44770                 GSE44770          skipped: no usable disease column
# GSE4757                   GSE4757          skipped: no usable disease column
# GSE6834                   GSE6834 skipped: replacement has 1 row, data has 0

# Building heatmap...
# Warning message:
# Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
# ℹ Please use `linewidth` instead. 
# null device 
#           1 
#   saved: 10_validation_heatmap
# null device 
#           1 
#   saved: 10_validation_bar

# Saved files:
#   10_multi_cohort_validation.csv           exists=TRUE size=6.0 KB
#   10_validation_summary.csv                exists=TRUE size=0.6 KB
#   plots/10_validation_heatmap.png          exists=TRUE size=22.8 KB
#   plots/10_validation_bar.png              exists=TRUE size=20.2 KB

# [Done] exited with code=0 in 459.42 seconds

