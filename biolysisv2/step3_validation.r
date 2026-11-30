# =============================================================
# Script: biolysis/step3_validation.r
# Purpose: STEP 3 — Validate 115 candidates across 6 cohorts
# Input : outputs/step2_candidate_genes.csv
#         data/matrix/GSE*.txt
#         data/gpl/GPL*.soft (or .annot / .annot.gz)
# Output: outputs/step3_validation_matrix.csv
#         outputs/step3_ranking.csv
#         outputs/step3_top10.csv
#         outputs/plots/step3_validation_heatmap.png
# =============================================================

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(data.table); library(ggplot2); library(dplyr); library(tidyr)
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

# =============================================================
# 1. Load candidates
# =============================================================
cat("=== STEP 3: MULTI-COHORT VALIDATION ===\n\n")
cand <- read.csv(file.path(OUT_DIR, "step2_candidate_genes.csv"))
cat("[1] Candidates to validate:", nrow(cand), "\n")
cand_genes <- cand$gene

# =============================================================
# 2. Manual dataset definitions (from our curated labels)
# =============================================================
datasets <- list(
  list(gse="GSE1297", gpl="GPL96", col="title",
       ad="Incipient|Moderate|Severe", ctrl="Control"),
  list(gse="GSE28146", gpl="GPL570", col="title",
       ad="Incipient|Moderate|Severe", ctrl="Control"),
  list(gse="GSE29378", gpl="GPL6947", col="title",
       ad="AD", ctrl="Control"),
  list(gse="GSE33000", gpl="GPL4372", col="characteristics_ch2.3",
       ad="alzheimer", ctrl="non[- ]?dement"),
  list(gse="GSE36980", gpl="GPL6244", col="title",
       ad="AD", ctrl="non-AD"),
  list(gse="GSE44770", gpl="GPL4372", col="characteristics_ch2",
       ad="disease: A|^A$", ctrl="disease: N|^N$")
)

clean_str <- function(x) gsub("\\s+", " ", trimws(gsub("\u00a0", " ", as.character(x))))

read_gpl <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  if (any(grepl("!platform_table_begin", lines))) {
    s <- grep("!platform_table_begin", lines) + 1
    e <- grep("!platform_table_end",   lines) - 1
    lines <- lines[s:e]
  } else {
    s <- grep("^ID\t", lines)[1]
    if (!is.na(s)) lines <- lines[s:length(lines)]
  }
  fread(text = lines, sep = "\t", header = TRUE,
        data.table = FALSE, quote = "", showProgress = FALSE)
}

find_gpl <- function(gpl_id) {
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

# =============================================================
# 3. Run validation per dataset
# =============================================================
results <- list()
status  <- list()

for (ds in datasets) {
  gse <- ds$gse
  cat("\nProcessing", gse, "...\n")
  
  res <- tryCatch({
    f <- file.path(DATA_DIR, paste0(gse, "_series_matrix.txt"))
    if (!file.exists(f)) stop("file not found")
    gse_obj <- getGEO(filename = f, GSEMatrix = TRUE, getGPL = FALSE)
    expr  <- exprs(gse_obj)
    pheno <- pData(gse_obj)
    cat("  Raw:", nrow(expr), "probes x", ncol(expr), "samples\n")
    
    # Labels
    if (!ds$col %in% colnames(pheno)) stop(paste("column not found:", ds$col))
    v <- clean_str(pheno[[ds$col]])
    is_ad   <- grepl(ds$ad,   v, ignore.case = TRUE)
    is_ctrl <- grepl(ds$ctrl, v, ignore.case = TRUE)
    is_ad   <- is_ad   & !is_ctrl
    is_ctrl <- is_ctrl & !is_ad
    keep <- is_ad | is_ctrl
    expr  <- expr[, keep, drop = FALSE]
    pheno <- pheno[keep, , drop = FALSE]
    pheno$disease_state <- factor(ifelse(is_ad[keep], "AD", "Control"),
                                  levels = c("Control","AD"))
    cat("  AD:", sum(pheno$disease_state == "AD"),
        " Control:", sum(pheno$disease_state == "Control"), "\n")
    
    if (max(expr, na.rm = TRUE) > 100) expr <- log2(expr + 1)
    
    # Probe -> gene
    gpl_f <- find_gpl(ds$gpl)
    if (is.null(gpl_f)) stop(paste("no GPL file for", ds$gpl))
    gpl <- read_gpl(gpl_f)
    id_col  <- intersect(c("ID","ID_REF","Probe_Id","probe_id"), colnames(gpl))[1]
    sym_col <- intersect(c("Gene Symbol","Gene symbol","Symbol",
                           "ILMN_Gene","gene_assignment"), colnames(gpl))[1]
    if (is.na(id_col) || is.na(sym_col)) stop("GPL columns missing")
    gpl_map <- data.frame(probe_id = as.character(gpl[[id_col]]),
                          symbol   = as.character(gpl[[sym_col]]),
                          stringsAsFactors = FALSE)
    gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
    gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                       gpl_map$symbol != "" & gpl_map$symbol != "---", ]
    expr_df <- as.data.frame(expr)
    expr_df$probe_id <- rownames(expr_df)
    expr_df <- merge(gpl_map, expr_df, by = "probe_id")
    if (nrow(expr_df) == 0) stop("probe merge empty")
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

# =============================================================
# 4. Combine validation results
# =============================================================
val <- do.call(rbind, results)
rownames(val) <- NULL

# Add discovery direction
disc <- cand[, c("gene","logFC")]
colnames(disc) <- c("gene","logFC_discovery")
val <- merge(val, disc, by = "gene", all.x = TRUE)
val$same_direction <- sign(val$logFC) == sign(val$logFC_discovery)
val$replicated     <- val$same_direction & val$P.Value < 0.05
val$replicated_fdr <- val$same_direction & val$adj.P.Val < 0.05

write.csv(val, file.path(OUT_DIR, "step3_validation_matrix.csv"),
          row.names = FALSE)

# =============================================================
# 5. Rank genes
# =============================================================
summary <- val %>%
  group_by(gene) %>%
  summarise(
    n_datasets        = n(),
    n_same_direction  = sum(same_direction, na.rm = TRUE),
    n_nominal_p       = sum(replicated, na.rm = TRUE),
    n_FDR             = sum(replicated_fdr, na.rm = TRUE),
    mean_logFC        = mean(logFC, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_FDR), desc(n_nominal_p),
          desc(n_same_direction), desc(mean_logFC))

write.csv(summary, file.path(OUT_DIR, "step3_ranking.csv"), row.names = FALSE)

# Top 10
top10 <- head(summary, 10)
write.csv(top10, file.path(OUT_DIR, "step3_top10.csv"), row.names = FALSE)

cat("\n=== STEP 3 RESULTS ===\n")
cat("  Total genes validated:", nrow(summary), "\n")
cat("  Genes with FDR >= 2 cohorts:", sum(summary$n_FDR >= 2), "\n")
cat("  Genes with nominal p >= 2 cohorts:", sum(summary$n_nominal_p >= 2), "\n")

cat("\n  === TOP 10 GENES ===\n")
print(top10)

# =============================================================
# 6. Heatmap
# =============================================================
plot_df <- val %>%
  mutate(sig_label = ifelse(replicated_fdr, "FDR<0.05",
                     ifelse(replicated, "p<0.05",
                     ifelse(same_direction, "dir only", "opposite"))))

plot_df$gene <- factor(plot_df$gene, levels = rev(top10$gene))
plot_df$dataset <- factor(plot_df$dataset)
plot_df$sig_label <- factor(plot_df$sig_label,
                            levels = c("FDR<0.05","p<0.05",
                                       "dir only","opposite"))

p_hm <- ggplot(plot_df, aes(x = dataset, y = gene, fill = sig_label)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", logFC)), size = 2.3) +
  scale_fill_manual(values = c("FDR<0.05"     = "#1a9850",
                               "p<0.05"       = "#a6d96a",
                               "dir only"     = "#fee08b",
                               "opposite"     = "#d73027")) +
  labs(title = "Step 3: Validation of top candidates across 6 cohorts",
       subtitle = "Cell text = logFC; color = replication level",
       x = NULL, y = NULL, fill = "Replication") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")

png(file.path(PLOT_DIR, "step3_validation_heatmap.png"),
    width = 9*150, height = 6*150, res = 150)
print(p_hm)
dev.off()
cat("  saved: step3_validation_heatmap.png\n")

cat("\n=== STEP 3 COMPLETE ===\n")
cat("  Saved:\n")
for (f in c("step3_validation_matrix.csv",
            "step3_ranking.csv",
            "step3_top10.csv",
            "plots/step3_validation_heatmap.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("    %-36s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}