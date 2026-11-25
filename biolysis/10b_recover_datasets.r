# =============================================================
# Script: biolysis/10b_recover_datasets.r
# Purpose: Retry skipped datasets with relaxed disease matcher
# Input : outputs/09_top15_candidates.csv
#         data/matrix/*_series_matrix.txt
# Output: outputs/10b_recovered_validation.csv
#         outputs/10b_validation_summary.csv
#         outputs/plots/10b_recovered_heatmap.png
# =============================================================

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(data.table); library(ggplot2); library(dplyr)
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

cand       <- read.csv(file.path(OUT_DIR, "09_top15_candidates.csv"))
cand_genes <- cand$gene

# Only retry the 5 that failed
retry <- c("GSE33000", "GSE44770", "GSE36980", "GSE4757", "GSE37263")
cat("Retrying:", paste(retry, collapse = ", "), "\n\n")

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
    p <- file.path(GPL_DIR, f); if (file.exists(p)) return(p)
  }
  NULL
}

# ============================================================
# RELAXED disease matcher — accepts more label vocab
# ============================================================
find_disease_col_relaxed <- function(pd) {
  AD_TERMS   <- c("alzheimer", "\\bad\\b", "affected", "dementia",
                  "demented", "disease state: alzheimer",
                  "case", "pathological")
  CTRL_TERMS <- c("^normal$", "control", "non[- ]?dement", "unaffected",
                  "non[- ]?alzheimer", "healthy", "no dementia",
                  "control \\(", "\\) control", "ctr", "ctl",
                  "non-cognitively impaired")
  
  for (col in colnames(pd)) {
    v <- tolower(clean_str(pd[[col]]))
    has_ad   <- Reduce(`|`, lapply(AD_TERMS,   function(p) grepl(p, v)))
    has_ctrl <- Reduce(`|`, lapply(CTRL_TERMS, function(p) grepl(p, v)))
    # Must be mutually exclusive-ish, cover ≥70% of samples, ≥3 per group
    overlap  <- has_ad & has_ctrl
    has_ad   <- has_ad & !overlap
    n_ad     <- sum(has_ad); n_ctrl <- sum(has_ctrl)
    cov      <- sum(has_ad | has_ctrl) / length(v)
    if (n_ad >= 3 && n_ctrl >= 3 && cov >= 0.70) {
      out <- rep(NA_character_, length(v))
      out[has_ad]   <- "AD"
      out[has_ctrl] <- "Control"
      return(list(col = col, labels = out,
                  n_ad = n_ad, n_ctrl = n_ctrl, cov = round(cov, 2)))
    }
  }
  NULL
}

# ============================================================
# Robust probe→gene: try annotation first, then GPL soft
# ============================================================
build_gene_matrix <- function(expr, gpl_f) {
  gpl <- read_gpl(gpl_f)
  id_cands  <- c("ID","ID_REF","Probe_Id","probe_id","Illumina_ID","ProbeID")
  sym_cands <- c("Gene Symbol","Gene symbol","Symbol","Symbols","ILMN_Gene",
                 "gene_assignment","GENE_SYMBOL","Gene.Symbol","gene_symbol",
                 "Gene Symbol (if multi-mapped, use first)")
  id_col  <- intersect(id_cands,  colnames(gpl))[1]
  sym_col <- intersect(sym_cands, colnames(gpl))[1]
  if (is.na(id_col) || is.na(sym_col)) {
    # fuzzy fallbacks
    if (is.na(id_col))  id_col  <- grep("^id$|probe", colnames(gpl),
                                        ignore.case = TRUE, value = TRUE)[1]
    if (is.na(sym_col)) sym_col <- grep("gene.?sym|symbol",
                                        colnames(gpl),
                                        ignore.case = TRUE, value = TRUE)[1]
  }
  if (is.na(id_col) || is.na(sym_col))
    stop(paste("GPL columns unresolved. Have:", paste(colnames(gpl), collapse=",")))
  
  gpl_map <- data.frame(probe_id = as.character(gpl[[id_col]]),
                        symbol   = as.character(gpl[[sym_col]]),
                        stringsAsFactors = FALSE)
  # gene_assignment style: "NM_1 // SYMBOL // ..."
  if (grepl("gene_assignment", sym_col, ignore.case = TRUE))
    gpl_map$symbol <- sub("^[^/]*// *([^/]*) *//.*$", "\\1", gpl_map$symbol)
  gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
  gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                     gpl_map$symbol != "" & gpl_map$symbol != "---", ]
  
  expr_df <- as.data.frame(expr)
  expr_df$probe_id <- rownames(expr_df)
  expr_df <- merge(gpl_map, expr_df, by = "probe_id")
  if (nrow(expr_df) == 0)
    stop("probe-merge gave 0 rows — platform ID format mismatch")
  expr_df$mean_expr <- rowMeans(expr_df[, colnames(expr)], na.rm = TRUE)
  expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
  expr_df <- expr_df[!duplicated(expr_df$symbol), ]
  expr_g  <- as.matrix(expr_df[, colnames(expr)])
  rownames(expr_g) <- expr_df$symbol
  expr_g
}

# ============================================================
# Main loop
# ============================================================
results <- list(); status <- list()

for (gse in retry) {
  cat("==========================================================\n")
  cat("Processing", gse, "...\n")
  mat_file <- file.path(DATA_DIR, paste0(gse, "_series_matrix.txt"))
  if (!file.exists(mat_file)) {
    cat("  SKIPPED: file not found\n")
    status[[gse]] <- data.frame(dataset = gse, status = "file not found")
    next
  }
  
  res <- tryCatch({
    gse_obj <- getGEO(filename = mat_file, GSEMatrix = TRUE, getGPL = FALSE)
    expr  <- exprs(gse_obj); pheno <- pData(gse_obj)
    cat("  Raw:", nrow(expr), "probes x", ncol(expr), "samples\n")
    
    det <- find_disease_col_relaxed(pheno)
    if (is.null(det)) {
      cat("  Disease-like columns:\n")
      for (c in grep("charac|title|source|disease|group|diag|braak|condition",
                     colnames(pheno), ignore.case = TRUE, value = TRUE))
        cat("   ", c, "->", paste(head(unique(pheno[[c]]), 6), collapse=" | "), "\n")
      stop("relaxed matcher failed")
    }
    cat("  Disease col:", det$col, " AD=", det$n_ad,
        " Control=", det$n_ctrl, " coverage=", det$cov, "\n")
    pheno$disease_state <- det$labels
    keep  <- !is.na(pheno$disease_state)
    expr  <- expr[, keep, drop = FALSE]
    pheno <- pheno[keep, , drop = FALSE]
    
    if (max(expr, na.rm = TRUE) > 100) expr <- log2(expr + 1)
    
    gpl_id <- as.character(pheno$platform_id[1])
    gpl_f  <- find_gpl_file(gpl_id)
    if (is.null(gpl_f)) stop(paste("no GPL file for", gpl_id))
    cat("  GPL:", basename(gpl_f), "\n")
    
    expr_g <- build_gene_matrix(expr, gpl_f)
    cat("  Gene matrix:", nrow(expr_g), "genes\n")
    
    pheno$disease_state <- factor(pheno$disease_state,
                                  levels = c("Control","AD"))
    design <- model.matrix(~ disease_state, data = pheno)
    fit    <- eBayes(lmFit(expr_g, design))
    tt     <- topTable(fit, coef = "disease_stateAD",
                       number = Inf, sort.by = "P")
    tt$gene <- rownames(tt)
    sub <- tt[tt$gene %in% cand_genes,
              c("gene","logFC","AveExpr","t","P.Value","adj.P.Val")]
    sub$dataset <- gse
    sub$n_AD    <- det$n_ad
    sub$n_CT    <- det$n_ctrl
    cat("  Candidates found:", nrow(sub), "/", length(cand_genes), "\n")
    
    results[[gse]] <- sub
    status[[gse]]  <- data.frame(dataset = gse,
                                 status = paste("ok,", nrow(sub), "candidates"))
    TRUE
  }, error = function(e) {
    cat("  SKIPPED:", conditionMessage(e), "\n")
    status[[gse]] <- data.frame(dataset = gse,
                                status = paste("skipped:", conditionMessage(e)))
    FALSE
  })
}

# ---------- Combine with previous validation ----------
old_val <- read.csv(file.path(OUT_DIR, "10_multi_cohort_validation.csv"))
new_val <- if (length(results)) do.call(rbind, results) else NULL

if (!is.null(new_val)) {
  # Ensure same columns as old_val
  common_cols <- intersect(colnames(old_val), colnames(new_val))
  new_val <- new_val[, common_cols]
  combined <- rbind(old_val[, common_cols], new_val)
} else {
  combined <- old_val
}

# Recompute direction vs GSE5281
disc <- cand[, c("gene","logFC_5281")]
combined <- merge(combined, disc, by = "gene", all.x = TRUE)
combined$same_direction <- sign(combined$logFC) == sign(combined$logFC_5281)
combined$replicated     <- combined$same_direction & combined$P.Value < 0.05

write.csv(combined, file.path(OUT_DIR, "10b_recovered_validation.csv"),
          row.names = FALSE)

gene_summary <- combined %>%
  group_by(gene) %>%
  summarise(n_datasets       = n(),
            n_same_direction = sum(same_direction, na.rm = TRUE),
            n_nominal_p      = sum(replicated, na.rm = TRUE),
            mean_logFC       = mean(logFC, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(desc(n_nominal_p), desc(n_same_direction), gene)

write.csv(gene_summary, file.path(OUT_DIR, "10b_validation_summary.csv"),
          row.names = FALSE)

cat("\n==========================================================\n")
cat("COMBINED VALIDATION SUMMARY\n")
cat("==========================================================\n")
print(gene_summary)

status_df <- do.call(rbind, status)
cat("\nDatasets attempted this pass:\n"); print(status_df)
cat("\nTotal datasets in combined table:",
    length(unique(combined$dataset)), "\n")

# ---------- Heatmap of combined ----------
plot_df <- combined %>%
  mutate(sig_label = ifelse(replicated, "p<0.05",
                     ifelse(same_direction, "dir only", "opposite")))
plot_df$gene    <- factor(plot_df$gene, levels = rev(gene_summary$gene))
plot_df$dataset <- factor(plot_df$dataset)
plot_df$sig_label <- factor(plot_df$sig_label,
                            levels = c("p<0.05","dir only","opposite"))
p_hm <- ggplot(plot_df, aes(x = dataset, y = gene, fill = sig_label)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("p<0.05"   = "#1a9850",
                               "dir only" = "#fee08b",
                               "opposite" = "#d73027")) +
  labs(title = "Combined multi-cohort validation",
       subtitle = "Green=p<0.05 & same direction; Yellow=direction ok; Red=opposite",
       x = NULL, y = NULL, fill = "Replication") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")
png(file.path(PLOT_DIR, "10b_recovered_heatmap.png"),
    width = 11*150, height = 6*150, res = 150)
print(p_hm); dev.off()
cat("  saved: 10b_recovered_heatmap\n")

# ---------- Final tier assignment ----------
cat("\n=== FINAL TIER CLASSIFICATION ===\n")
gene_summary$tier <- ifelse(gene_summary$n_nominal_p >= 2 &
                             gene_summary$n_same_direction == gene_summary$n_datasets,
                             "Tier 1",
                      ifelse(gene_summary$n_nominal_p >= 1 &
                             gene_summary$n_same_direction >= 2,
                             "Tier 2",
                      ifelse(gene_summary$n_same_direction >= 2,
                             "Tier 3", "Drop")))
print(gene_summary)
write.csv(gene_summary, file.path(OUT_DIR, "10b_validation_summary.csv"),
          row.names = FALSE)

cat("\nSaved:\n")
for (f in c("10b_recovered_validation.csv","10b_validation_summary.csv",
            "plots/10b_recovered_heatmap.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-40s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}