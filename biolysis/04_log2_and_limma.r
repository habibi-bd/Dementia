# =============================================================
# Script: biolysis/04_log2_and_limma.r
# =============================================================

suppressPackageStartupMessages({ library(limma); library(data.table) })

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(p)) return(dirname(normalizePath(p)))
  }
  getwd()
}
SCRIPT_DIR <- get_script_dir()
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
GPL_DIR    <- file.path(SCRIPT_DIR, "..", "data", "gpl")

obj <- readRDS(file.path(OUT_DIR, "03_gse5281_clean.rds"))
expr_raw <- obj$expr; pheno <- obj$pheno
cat("Input:", nrow(expr_raw), "probes x", ncol(expr_raw), "samples\n")

# ---------- 1. Log2 ----------
if (max(expr_raw, na.rm = TRUE) > 100) {
  expr_log <- log2(expr_raw + 1)
  cat("Applied log2(x+1). Range:",
      round(min(expr_log, na.rm = TRUE), 2), "-",
      round(max(expr_log, na.rm = TRUE), 2), "\n")
} else {
  expr_log <- expr_raw
  cat("Already log-scaled.\n")
}

# ---------- 2. Find GPL annotation ----------
gpl_candidates <- c("GPL570.annot.gz", "GPL570.annot",
                    "GPL570.soft.gz",  "GPL570.soft",
                    "GPL570.txt.gz",   "GPL570.txt")
gpl_file <- NULL
for (f in gpl_candidates) {
  p <- file.path(GPL_DIR, f)
  if (file.exists(p)) { gpl_file <- p; break }
}
if (is.null(gpl_file)) { print(list.files(GPL_DIR)); stop("No GPL570 annotation file found.") }
cat("Using annotation:", basename(gpl_file), "\n")

# ---------- 3. Parse annotation ----------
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
gpl_raw <- read_gpl(gpl_file)
cat("Annotation rows:", nrow(gpl_raw), " columns:", ncol(gpl_raw), "\n")

# ---------- 4. Symbol column ----------
sym_col <- grep("Gene.?symbol|^Symbol$|gene_assignment", colnames(gpl_raw),
                ignore.case = TRUE, value = TRUE)[1]
if (is.na(sym_col)) { print(colnames(gpl_raw)); stop("No symbol column.") }
cat("Using symbol column:", sym_col, "\n")

gpl <- data.frame(probe_id = gpl_raw$ID,
                  symbol   = gpl_raw[[sym_col]],
                  stringsAsFactors = FALSE)
if (grepl("gene_assignment", sym_col, ignore.case = TRUE)) {
  gpl$symbol <- sub("^[^/]*// *([^/]*) *//.*$", "\\1", gpl$symbol)
}
gpl$symbol <- sub(" ?///.*$", "", gpl$symbol)
gpl <- gpl[!is.na(gpl$symbol) & gpl$symbol != "" & gpl$symbol != "---", ]
cat("Probes with gene symbol:", nrow(gpl), "\n")

# ---------- 5. Collapse probes -> genes ----------
sample_cols <- colnames(expr_log)                # capture BEFORE adding cols
expr_df <- as.data.frame(expr_log)
expr_df$probe_id <- rownames(expr_df)
expr_df <- merge(gpl, expr_df, by = "probe_id")

# mean over sample columns ONLY (by name, not by position)
expr_df$mean_expr <- rowMeans(expr_df[, sample_cols, drop = FALSE], na.rm = TRUE)

expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
expr_df <- expr_df[!duplicated(expr_df$symbol), ]

# extract matrix using sample_cols by name — immune to column reordering
expr_gene <- as.matrix(expr_df[, sample_cols, drop = FALSE])
rownames(expr_gene) <- expr_df$symbol

cat("Gene-level matrix:", nrow(expr_gene), "genes x",
    ncol(expr_gene), "samples\n")
cat("expr_gene columns (first 3):", head(colnames(expr_gene), 3), "\n")
stopifnot(all(sample_cols %in% colnames(expr_gene)))

# ---------- 6. Align pheno to expr_gene ----------
if (is.null(rownames(pheno)) || !all(colnames(expr_gene) %in% rownames(pheno))) {
  rownames(pheno) <- pheno$geo_accession
}
stopifnot(all(colnames(expr_gene) %in% rownames(pheno)))

pheno <- pheno[match(colnames(expr_gene), rownames(pheno)), , drop = FALSE]
pheno$disease_state <- factor(pheno$disease_state, levels = c("Control", "AD"))
pheno$brain_region  <- factor(pheno$brain_region)

stopifnot(nrow(pheno) == ncol(expr_gene))
stopifnot(all(!is.na(pheno$disease_state)))
stopifnot(all(!is.na(pheno$brain_region)))

cat("\nDesign table:\n"); print(table(pheno$brain_region, pheno$disease_state))

design <- model.matrix(~ brain_region + disease_state, data = pheno)
cat("\nDesign dimensions:", nrow(design), "x", ncol(design), "\n")
cat("expr_gene dims   :", nrow(expr_gene), "x", ncol(expr_gene), "\n")
stopifnot(nrow(design) == ncol(expr_gene))

fit <- eBayes(lmFit(expr_gene, design))
tt  <- topTable(fit, coef = "disease_stateAD", number = Inf, sort.by = "P")
tt$gene <- rownames(tt); tt <- tt[, c("gene", setdiff(colnames(tt), "gene"))]
cat("\nTop 10 DE genes (pooled, region-adjusted):\n"); print(head(tt, 10))

# ---------- 7. Per-region ----------
per_region <- list()
for (reg in levels(pheno$brain_region)) {
  idx <- pheno$brain_region == reg
  if (sum(idx) < 8) next
  ph  <- droplevels(pheno[idx, ])
  if (length(unique(ph$disease_state)) < 2) next
  dsn <- model.matrix(~ disease_state, data = ph)
  f   <- eBayes(lmFit(expr_gene[, idx], dsn))
  t_r <- topTable(f, coef = "disease_stateAD", number = Inf, sort.by = "P")
  t_r$gene <- rownames(t_r); t_r$brain_region <- reg
  per_region[[reg]] <- t_r[, c("gene","brain_region","logFC","AveExpr",
                               "t","P.Value","adj.P.Val","B")]
  cat(sprintf("  %-24s  n_AD=%2d n_CT=%2d  sig=%d\n", reg,
              sum(ph$disease_state=="AD"), sum(ph$disease_state=="Control"),
              sum(t_r$adj.P.Val < 0.05)))
}
per_region_df <- do.call(rbind, per_region)

# ---------- 8. Save ----------
out1 <- file.path(OUT_DIR, "04_limma_results.csv")
out2 <- file.path(OUT_DIR, "04_limma_by_region.csv")
write.csv(tt,            out1, row.names = FALSE)
write.csv(per_region_df, out2, row.names = FALSE)
cat("\nSaved:\n")
for (f in c(out1, out2))
  cat(sprintf("  %-32s exists=%s size=%.1f KB\n",
              basename(f), file.exists(f), file.info(f)$size/1024))

cat("\nSignificance summary (pooled):\n")
cat("  adj.P < 0.05            :", sum(tt$adj.P.Val < 0.05), "\n")
cat("  adj.P < 0.05 & |logFC|>1:", sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1), "\n")