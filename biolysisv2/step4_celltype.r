# =============================================================
# Script: biolysisv2/step4_celltype_base.r
# Purpose: STEP 4 — Cell-type correlation using ONLY base R
# Patched for GEOquery 2.82.0 (returnType = "ExpressionSet")
# =============================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(ggplot2)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
DATA_DIR   <- file.path(SCRIPT_DIR, "..", "data", "matrix")
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=== STEP 4: CELL-TYPE CORRELATION (base R) ===\n\n")

# =============================================================
# 1. Load expression — patched with returnType
# =============================================================
# =============================================================
# 1. Load expression + GPL annotation
# =============================================================
cat("[1] Loading GSE5281...\n")
gse <- getGEO(filename = file.path(DATA_DIR, "GSE5281_series_matrix.txt"),
              GSEMatrix = TRUE,
              getGPL    = FALSE,
              returnType = "ExpressionSet")
expr_raw <- log2(exprs(gse) + 1)
meta     <- read.csv(file.path(OUT_DIR, "step1_metadata_clean.csv"))

# Find GPL file — try .gz first, then uncompressed
gpl_candidates <- c(
  file.path(SCRIPT_DIR, "..", "data", "gpl", "GPL570.annot.gz"),
  file.path(SCRIPT_DIR, "..", "data", "gpl", "GPL570.annot"),
  file.path(SCRIPT_DIR, "..", "data", "gpl", "GPL570.soft"),
  file.path(SCRIPT_DIR, "..", "data", "gpl", "GPL570.soft.gz")
)
gpl_path <- NULL
for (p in gpl_candidates) {
  if (file.exists(p)) { gpl_path <- p; break }
}
if (is.null(gpl_path)) stop("No GPL570 annotation file found in data/gpl/")

cat("  Using GPL:", basename(gpl_path), "\n")

# Read GPL — handle .gz and .soft formats
read_gpl_base <- function(path) {
  if (grepl("\\.gz$", path)) {
    con <- gzfile(path, "rt")
  } else {
    con <- file(path, "rt")
  }
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  
  # If .soft format, extract platform table
  if (any(grepl("!platform_table_begin", lines))) {
    s <- grep("!platform_table_begin", lines) + 1
    e <- grep("!platform_table_end",   lines) - 1
    lines <- lines[s:e]
    df <- read.delim(text = lines, sep = "\t", stringsAsFactors = FALSE,
                     quote = "", comment.char = "")
  } else {
    # .annot format — find the header row
    s <- grep("^ID\t", lines)[1]
    if (is.na(s)) stop("Cannot find ID row in GPL file")
    df <- read.delim(text = lines[s:length(lines)], sep = "\t",
                     stringsAsFactors = FALSE, quote = "",
                     comment.char = "")
  }
  df
}

gpl <- read_gpl_base(gpl_path)
sym_col <- grep("Gene.?symbol|^Symbol$", colnames(gpl),
                ignore.case = TRUE, value = TRUE)[1]
if (is.na(sym_col)) stop("No gene symbol column in GPL file")

gpl <- gpl[gpl$ID != "" & !is.na(gpl[[sym_col]]) &
            gpl[[sym_col]] != "" & gpl[[sym_col]] != "---", ]
gpl$symbol <- sub(" ?///.*$", "", gpl[[sym_col]])

expr_df <- data.frame(probe_id = rownames(expr_raw), expr_raw, check.names = FALSE)
expr_df <- merge(gpl[, c("ID","symbol")], expr_df,
                 by.x = "ID", by.y = "probe_id")
sample_cols <- colnames(expr_raw)
expr_df$mean_expr <- rowMeans(expr_df[, sample_cols], na.rm = TRUE)
expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
expr_df <- expr_df[!duplicated(expr_df$symbol), ]
expr_gene <- as.matrix(expr_df[, sample_cols])
rownames(expr_gene) <- expr_df$symbol
cat("  Gene matrix:", nrow(expr_gene), "genes x", ncol(expr_gene), "samples\n")

# =============================================================
# 2. Cell-type marker genes
# =============================================================
cat("\n[2] Defining cell-type marker gene sets...\n")
celltype_markers <- list(
  Neurons = c("RBFOX3","SNAP25","SYT1","SYP","NEFL","NEFM","NEFH",
              "MAP2","TUBB3","GRIN1","GRIN2B","SLC17A7","GAD1","GAD2"),
  Astrocytes = c("GFAP","AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1",
                 "S100B","APOE","CLU"),
  Microglia = c("AIF1","CD68","CX3CR1","P2RY12","TMEM119","CSF1R",
                "TYROBP","C1QA","C1QB","ITGAM"),
  Oligodendrocytes = c("MBP","PLP1","MOG","MAG","CNP","OLIG2","SOX10"),
  Endothelial = c("PECAM1","VWF","CLDN5","FLT1","KDR","CD34")
)
celltype_markers <- lapply(celltype_markers, function(gs) intersect(gs, rownames(expr_gene)))
for (ct in names(celltype_markers)) {
  cat(sprintf("  %-18s %2d marker genes\n", ct, length(celltype_markers[[ct]])))
}

# =============================================================
# 3. Cell-type scores
# =============================================================
cat("\n[3] Computing cell-type scores...\n")
zscore <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
expr_z <- t(apply(expr_gene, 1, zscore))

celltype_scores <- sapply(celltype_markers, function(gs) {
  colMeans(expr_z[gs, , drop = FALSE], na.rm = TRUE)
})
rownames(celltype_scores) <- colnames(expr_gene)
write.csv(celltype_scores, file.path(OUT_DIR, "step4_celltype_scores.csv"))
cat("  Cell types scored:", ncol(celltype_scores), "\n")

# =============================================================
# 4. Correlate top 10 genes
# =============================================================
cat("\n[4] Correlating top 10 genes with cell types...\n")
cand <- read.csv(file.path(OUT_DIR, "step3_top10.csv"))
cand_genes <- cand$gene
common <- intersect(cand_genes, rownames(expr_gene))
cat("  Top 10 genes found:", length(common), "/", length(cand_genes), "\n")

cor_mat <- matrix(NA, nrow = length(common), ncol = ncol(celltype_scores))
rownames(cor_mat) <- common
colnames(cor_mat) <- colnames(celltype_scores)
for (g in common) {
  for (ct in colnames(celltype_scores)) {
    cor_mat[g, ct] <- cor(expr_gene[g, ], celltype_scores[, ct],
                          use = "pairwise.complete.obs")
  }
}
write.csv(cor_mat, file.path(OUT_DIR, "step4_celltype_correlation.csv"))

cat("\n  Gene-celltype correlation matrix:\n")
print(round(cor_mat, 2))

# =============================================================
# 5. Classification
# =============================================================
cat("\n[5] Classification of top 10 genes:\n")

cat("\n  Cell-type proxies (|r| > 0.7):\n")
for (g in rownames(cor_mat)) {
  max_cor <- max(abs(cor_mat[g, ]))
  if (max_cor > 0.7) {
    ct <- colnames(cor_mat)[which.max(abs(cor_mat[g, ]))]
    cat(sprintf("    %-10s %.2f with %s\n", g, cor_mat[g, ct], ct))
  }
}

cat("\n  Cell-state genes (all |r| < 0.4):\n")
for (g in rownames(cor_mat)) {
  if (max(abs(cor_mat[g, ])) < 0.4) {
    cat(sprintf("    %s\n", g))
  }
}

cat("\n  Intermediate (0.4 <= max |r| <= 0.7):\n")
for (g in rownames(cor_mat)) {
  max_cor <- max(abs(cor_mat[g, ]))
  if (max_cor >= 0.4 && max_cor <= 0.7) {
    ct <- colnames(cor_mat)[which.max(abs(cor_mat[g, ]))]
    cat(sprintf("    %-10s %.2f with %s\n", g, cor_mat[g, ct], ct))
  }
}

# =============================================================
# 6. Heatmap
# =============================================================
cat("\n[6] Plotting heatmap...\n")
cor_long <- data.frame(
  gene = rep(rownames(cor_mat), ncol(cor_mat)),
  cell_type = rep(colnames(cor_mat), each = nrow(cor_mat)),
  correlation = as.numeric(cor_mat)
)
cor_long$gene <- factor(cor_long$gene, levels = rev(rownames(cor_mat)))

p <- ggplot(cor_long, aes(cell_type, gene, fill = correlation)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", correlation)), size = 3) +
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027",
                       midpoint = 0, limits = c(-1, 1)) +
  labs(title = "Gene-celltype correlation (top 10 candidates)",
       subtitle = "|r| > 0.7 = cell-type proxy; |r| < 0.4 = cell-state gene",
       x = NULL, y = NULL, fill = "Correlation") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(PLOT_DIR, "step4_celltype_heatmap.png"),
       p, width = 8, height = 6, dpi = 150, bg = "white")
cat("  saved: step4_celltype_heatmap.png\n")

cat("\n=== STEP 4 COMPLETE ===\n")
cat("  Saved:\n")
for (f in c("step4_celltype_scores.csv",
            "step4_celltype_correlation.csv",
            "plots/step4_celltype_heatmap.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("    %-40s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}