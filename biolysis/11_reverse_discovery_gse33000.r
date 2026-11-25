# =============================================================
# Script: biolysis/11_reverse_discovery_gse33000.r
# Purpose: Run discovery on GSE33000 (exclude HD) and compare
# =============================================================

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(data.table); library(dplyr)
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
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------- 1. Load ----------
cat("[1] Loading GSE33000...\n")
gse <- getGEO(filename = file.path(DATA_DIR, "GSE33000_series_matrix.txt"),
              GSEMatrix = TRUE, getGPL = FALSE)
expr  <- exprs(gse)
pheno <- pData(gse)
cat("  Raw:", nrow(expr), "probes x", ncol(expr), "samples\n")

# ---------- 2. Disease labels ----------
dcol <- "characteristics_ch2.3"
if (!dcol %in% colnames(pheno))
  stop("characteristics_ch2.3 not found — inspect pData manually")
v <- tolower(as.character(pheno[[dcol]]))
cat("  Unique disease values:\n"); print(table(v))

pheno$disease_state <- NA_character_
pheno$disease_state[grepl("alzheimer",      v)] <- "AD"
pheno$disease_state[grepl("non[- ]?dement", v)] <- "Control"
pheno$disease_state[grepl("huntington",     v)] <- "HD"
cat("  After labelling:\n"); print(table(pheno$disease_state, useNA = "ifany"))

keep <- pheno$disease_state %in% c("AD","Control")
expr  <- expr[,  keep, drop = FALSE]
pheno <- pheno[keep, , drop = FALSE]
cat("  Kept", ncol(expr), "samples (AD =",
    sum(pheno$disease_state == "AD"),
    ", Control =", sum(pheno$disease_state == "Control"), ")\n")

# ---------- 3. Log2 ----------
if (max(expr, na.rm = TRUE) > 100) {
  expr <- log2(expr + 1)
  cat("[3] Log2(x+1). Range:",
      round(min(expr, na.rm = TRUE), 2), "-",
      round(max(expr, na.rm = TRUE), 2), "\n")
} else {
  cat("[3] Already log-scaled\n")
}

# ---------- 4. Probe → gene ----------
cat("[4] Mapping probes → genes (GPL4372)...\n")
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
gpl <- read_gpl(file.path(GPL_DIR, "GPL4372.annot.gz"))
sym_col <- grep("Gene.?symbol|^Symbol$", colnames(gpl),
                ignore.case = TRUE, value = TRUE)[1]
gpl_map <- data.frame(probe_id = as.character(gpl$ID),
                      symbol   = as.character(gpl[[sym_col]]),
                      stringsAsFactors = FALSE)
gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                   gpl_map$symbol != "" & gpl_map$symbol != "---", ]

expr_df <- as.data.frame(expr)
expr_df$probe_id <- rownames(expr_df)
expr_df <- merge(gpl_map, expr_df, by = "probe_id")
expr_df$mean_expr <- rowMeans(expr_df[, colnames(expr)], na.rm = TRUE)
expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
expr_df <- expr_df[!duplicated(expr_df$symbol), ]
expr_g  <- as.matrix(expr_df[, colnames(expr)])
rownames(expr_g) <- expr_df$symbol
cat("  Gene matrix:", nrow(expr_g), "genes x", ncol(expr_g), "samples\n")

# ---------- 5. limma ----------
cat("[5] Running limma (AD vs Control)...\n")
pheno$disease_state <- factor(pheno$disease_state, levels = c("Control","AD"))
design <- model.matrix(~ disease_state, data = pheno)
fit    <- eBayes(lmFit(expr_g, design))
tt     <- topTable(fit, coef = "disease_stateAD", number = Inf, sort.by = "P")
tt$gene <- rownames(tt)
tt <- tt[, c("gene", setdiff(colnames(tt), "gene"))]

cat("  Significant (adj.P<0.05):", sum(tt$adj.P.Val < 0.05), "\n")
cat("  |logFC|>1 & adj.P<0.05  :",
    sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1), "\n")
cat("  Range of |logFC| (sig)  :",
    round(min(abs(tt$logFC[tt$adj.P.Val<0.05]), na.rm=TRUE), 3), "-",
    round(max(abs(tt$logFC[tt$adj.P.Val<0.05]), na.rm=TRUE), 3), "\n")

write.csv(tt, file.path(OUT_DIR, "11_gse33000_discovery.csv"), row.names = FALSE)

# ---------- 6. Compare with GSE5281 candidates ----------
cat("\n[6] Comparing with GSE5281 top 15 candidates...\n")
g5281_cand <- read.csv(file.path(OUT_DIR, "09_top15_candidates.csv"))

g5281_small <- g5281_cand[, c("gene","kME","GS_AD",
                               "logFC_5281","adj.P.Val_5281","score")]
g33000_small <- tt[, c("gene","logFC","P.Value","adj.P.Val")]
colnames(g33000_small) <- c("gene","logFC_33000","P.Value_33000","adj.P.Val_33000")

comp <- merge(g5281_small, g33000_small, by = "gene", all.x = TRUE)
comp$found_in_33000 <- !is.na(comp$P.Value_33000)
comp$same_direction <- comp$found_in_33000 &
  (sign(comp$logFC_5281) == sign(comp$logFC_33000))
comp$sig_in_33000 <- comp$found_in_33000 &
  (comp$adj.P.Val_33000 < 0.05) & comp$same_direction
comp$sig_in_33000[is.na(comp$sig_in_33000)] <- FALSE
comp$same_direction[is.na(comp$same_direction)] <- FALSE

write.csv(comp, file.path(OUT_DIR, "11_discovery_comparison.csv"),
          row.names = FALSE)

cat("  Found in GSE33000  :", sum(comp$found_in_33000), "/ 15\n")
cat("  Same direction     :", sum(comp$same_direction), "/",
    sum(comp$found_in_33000), "\n")
cat("  Significant (adj.P):", sum(comp$sig_in_33000), "/ 15\n")

cat("\n  Detail:\n")
print(comp[order(-comp$score),
           c("gene","kME","logFC_5281","logFC_33000",
             "P.Value_33000","adj.P.Val_33000",
             "same_direction","sig_in_33000")])

# ---------- 7. Top 15 from GSE33000 ----------
cat("\n[7] Top 15 genes from GSE33000 (by |logFC| among sig):\n")
sig_33000 <- tt[tt$adj.P.Val < 0.05, ]
sig_33000 <- sig_33000[order(-abs(sig_33000$logFC)), ]
top_33000 <- head(sig_33000, 15)
print(top_33000[, c("gene","logFC","adj.P.Val")])

overlap <- intersect(top_33000$gene, g5281_cand$gene)
cat("\n  Overlap between GSE33000 top15 (by |logFC|) and GSE5281 top15:",
    length(overlap), "genes\n")
if (length(overlap)) cat("  Overlapping genes:", paste(overlap, collapse=", "), "\n")

# ---------- Done ----------
cat("\nSaved:\n")
for (f in c("11_gse33000_discovery.csv","11_discovery_comparison.csv")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-38s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}