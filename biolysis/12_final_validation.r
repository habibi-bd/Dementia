# =============================================================
# Script: biolysis/12_final_validation.r
# Purpose: Definitive multi-cohort validation using manual labels
# Input : outputs/09_top15_candidates.csv
#         data/matrix/*_series_matrix.txt
# Output: outputs/12_final_validation_matrix.csv
#         outputs/12_final_ranking.csv
#         outputs/plots/12_final_heatmap.png
# =============================================================

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(data.table); library(ggplot2); library(dplyr)
})

# ---------- Paths ----------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
DATA_DIR   <- file.path(SCRIPT_DIR, "..", "data", "matrix")
GPL_DIR    <- file.path(SCRIPT_DIR, "..", "data", "gpl")
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

cand <- read.csv(file.path(OUT_DIR, "09_top15_candidates.csv"))
cand_genes <- cand$gene
cat("Candidates:", paste(cand_genes, collapse=", "), "\n\n")

# ============================================================
# MANUAL LABEL DEFINITIONS (from your audit Table 2)
# ============================================================
# Each entry:
#   gse          : dataset ID (must match series matrix filename)
#   gpl          : platform ID
#   disease_col  : column in pData
#   ad_pattern   : regex matching AD samples
#   ctrl_pattern : regex matching Control samples
#   notes        : any exclusion notes
# ============================================================

datasets <- list(
  list(gse = "GSE1297",
       gpl = "GPL96",
       disease_col = "title",
       ad_pattern  = "Incipient|Moderate|Severe",
       ctrl_pattern= "Control",
       notes       = "AD stages collapsed"),
  
  list(gse = "GSE16759",
       gpl = "GPL570",
       disease_col = "title",
       ad_pattern  = "Alzheimer",
       ctrl_pattern= "Control",
       notes       = "n=16 small"),
  
  list(gse = "GSE28146",
       gpl = "GPL570",
       disease_col = "title",
       ad_pattern  = "Incipient|Moderate|Severe",
       ctrl_pattern= "Control",
       notes       = "AD stages collapsed"),
  
  list(gse = "GSE29378",
       gpl = "GPL6947",
       disease_col = "title",
       ad_pattern  = "AD",
       ctrl_pattern= "Control",
       notes       = "CA1 + CA3"),
  
  list(gse = "GSE33000",
       gpl = "GPL4372",
       disease_col = "characteristics_ch2.3",
       ad_pattern  = "alzheimer",
       ctrl_pattern= "non[- ]?dement",
       notes       = "HD excluded"),
  
  list(gse = "GSE36980",
       gpl = "GPL6244",
       disease_col = "title",
       ad_pattern  = "AD",
       ctrl_pattern= "non-AD",
       notes       = "FC + TC + HI"),
  
  list(gse = "GSE37263",
       gpl = "GPL5175",
       disease_col = "title",
       ad_pattern  = "AD|Alzheimer",
       ctrl_pattern= "CNT|control",
       notes       = "n=16 small"),
  
  list(gse = "GSE44770",
       gpl = "GPL4372",
       disease_col = "characteristics_ch2",
       ad_pattern  = "disease: A|^A$",
       ctrl_pattern= "disease: N|^N$",
       notes       = "A=affected, N=normal")
)

# ============================================================
# Helpers
# ============================================================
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
    s <- grep("^ID\t", lines)[1]; if (!is.na(s)) lines <- lines[s:length(lines)]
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

# ============================================================
# Main loop
# ============================================================
results <- list(); status <- list()

for (ds in datasets) {
  gse <- ds$gse
  cat("==========================================================\n")
  cat("Processing", gse, " (", ds$notes, ")\n")
  
  res <- tryCatch({
    f <- file.path(DATA_DIR, paste0(gse, "_series_matrix.txt"))
    if (!file.exists(f)) stop("file not found")
    gse_obj <- getGEO(filename = f, GSEMatrix = TRUE, getGPL = FALSE)
    expr  <- exprs(gse_obj); pheno <- pData(gse_obj)
    cat("  Raw:", nrow(expr), "probes x", ncol(expr), "samples\n")
    
    # Apply manual labels
    if (!ds$disease_col %in% colnames(pheno))
      stop(paste("column not found:", ds$disease_col))
    v <- clean_str(pheno[[ds$disease_col]])
    is_ad   <- grepl(ds$ad_pattern,   v, ignore.case = TRUE)
    is_ctrl <- grepl(ds$ctrl_pattern, v, ignore.case = TRUE)
    # Exclude ambiguous (both match) — like HD
    is_ad   <- is_ad   & !is_ctrl
    is_ctrl <- is_ctrl & !is_ad
    
    cat("  AD:", sum(is_ad), " Control:", sum(is_ctrl), "\n")
    if (sum(is_ad) < 5 || sum(is_ctrl) < 5)
      stop("too few samples after labelling")
    
    keep  <- is_ad | is_ctrl
    expr  <- expr[,  keep, drop = FALSE]
    pheno <- pheno[keep, , drop = FALSE]
    pheno$disease_state <- factor(ifelse(is_ad[keep], "AD", "Control"),
                                  levels = c("Control","AD"))
    
    # Log2 if needed
    if (max(expr, na.rm = TRUE) > 100) expr <- log2(expr + 1)
    
    # Probe → gene
    gpl_f <- find_gpl_file(ds$gpl)
    if (is.null(gpl_f)) stop(paste("no GPL file for", ds$gpl))
    gpl <- read_gpl(gpl_f)
    id_col  <- intersect(c("ID","ID_REF","Probe_Id","probe_id"), colnames(gpl))[1]
    sym_col <- intersect(c("Gene Symbol","Gene symbol","Symbol",
                           "ILMN_Gene","gene_assignment"), colnames(gpl))[1]
    if (is.na(id_col) || is.na(sym_col))
      stop(paste("GPL", ds$gpl, "columns missing; have:",
                 paste(head(colnames(gpl), 10), collapse=",")))
    gpl_map <- data.frame(probe_id = as.character(gpl[[id_col]]),
                          symbol   = as.character(gpl[[sym_col]]),
                          stringsAsFactors = FALSE)
    gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
    gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                       gpl_map$symbol != "" & gpl_map$symbol != "---", ]
    
    expr_df <- as.data.frame(expr)
    expr_df$probe_id <- rownames(expr_df)
    expr_df <- merge(gpl_map, expr_df, by = "probe_id")
    if (nrow(expr_df) == 0) stop("probe-merge empty")
    expr_df$mean_expr <- rowMeans(expr_df[, colnames(expr)], na.rm = TRUE)
    expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
    expr_df <- expr_df[!duplicated(expr_df$symbol), ]
    expr_g  <- as.matrix(expr_df[, colnames(expr)])
    rownames(expr_g) <- expr_df$symbol
    cat("  Gene matrix:", nrow(expr_g), "genes\n")
    
    # limma
    design <- model.matrix(~ disease_state, data = pheno)
    fit    <- eBayes(lmFit(expr_g, design))
    tt     <- topTable(fit, coef = "disease_stateAD",
                       number = Inf, sort.by = "P")
    tt$gene <- rownames(tt)
    
    sub <- tt[tt$gene %in% cand_genes,
              c("gene","logFC","P.Value","adj.P.Val")]
    sub$dataset <- gse
    sub$n_AD    <- sum(pheno$disease_state == "AD")
    sub$n_CT    <- sum(pheno$disease_state == "Control")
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

# ============================================================
# Combine
# ============================================================
if (length(results) == 0) stop("No datasets processed successfully")
val <- do.call(rbind, results); rownames(val) <- NULL

# Direction vs GSE5281
val <- merge(val, cand[, c("gene","logFC_5281")], by = "gene", all.x = TRUE)
val$same_direction <- sign(val$logFC) == sign(val$logFC_5281)
val$replicated     <- val$same_direction & val$P.Value < 0.05
val$replicated_fdr <- val$same_direction & val$adj.P.Val < 0.05

write.csv(val, file.path(OUT_DIR, "12_final_validation_matrix.csv"),
          row.names = FALSE)

# Per-gene summary
gene_summary <- val %>%
  group_by(gene) %>%
  summarise(
    n_datasets         = n(),
    n_same_direction   = sum(same_direction, na.rm = TRUE),
    n_nominal_p        = sum(replicated, na.rm = TRUE),
    n_FDR              = sum(replicated_fdr, na.rm = TRUE),
    mean_logFC         = mean(logFC, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_FDR), desc(n_nominal_p),
          desc(n_same_direction), gene)

write.csv(gene_summary, file.path(OUT_DIR, "12_final_ranking.csv"),
          row.names = FALSE)

cat("\n==========================================================\n")
cat("FINAL RANKING (across", length(results), "validation cohorts)\n")
cat("==========================================================\n")
print(as.data.frame(gene_summary))

# Dataset status
cat("\nDatasets:\n")
print(do.call(rbind, status))

# ============================================================
# Heatmap
# ============================================================
plot_df <- val %>%
  mutate(sig_label = ifelse(replicated_fdr, "FDR < 0.05",
                     ifelse(replicated, "p < 0.05",
                     ifelse(same_direction, "direction only",
                            "opposite"))))
plot_df$gene    <- factor(plot_df$gene, levels = rev(gene_summary$gene))
plot_df$dataset <- factor(plot_df$dataset)
plot_df$sig_label <- factor(plot_df$sig_label,
                            levels = c("FDR < 0.05","p < 0.05",
                                       "direction only","opposite"))

p_hm <- ggplot(plot_df, aes(x = dataset, y = gene, fill = sig_label)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", logFC)), size = 2.2) +
  scale_fill_manual(values = c("FDR < 0.05"     = "#1a9850",
                               "p < 0.05"       = "#a6d96a",
                               "direction only" = "#fee08b",
                               "opposite"       = "#d73027")) +
  labs(title = "Final multi-cohort validation of 15 candidates",
       subtitle = "Cell text = logFC (AD vs Control); color = replication level",
       x = NULL, y = NULL, fill = "Replication") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

png(file.path(PLOT_DIR, "12_final_heatmap.png"),
    width = 10*150, height = 7*150, res = 150)
print(p_hm); dev.off()
cat("  saved: 12_final_heatmap\n")

# ============================================================
# Tier assignment
# ============================================================
gene_summary$tier <- ifelse(
  gene_summary$n_FDR >= 2, "Tier 1 (FDR-replicated)",
  ifelse(gene_summary$n_nominal_p >= 3 |
         (gene_summary$n_nominal_p >= 2 & gene_summary$n_same_direction >= 5),
         "Tier 2 (strong p-replication)",
  ifelse(gene_summary$n_nominal_p >= 1,
         "Tier 3 (partial)",
         "Drop")))

cat("\n=== FINAL TIER CLASSIFICATION ===\n")
print(as.data.frame(gene_summary[, c("gene","n_datasets","n_same_direction",
                                      "n_nominal_p","n_FDR","tier")]))
write.csv(gene_summary, file.path(OUT_DIR, "12_final_ranking.csv"),
          row.names = FALSE)

cat("\nSaved:\n")
for (f in c("12_final_validation_matrix.csv","12_final_ranking.csv",
            "plots/12_final_heatmap.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-40s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}