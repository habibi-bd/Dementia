# =============================================================
# Script: biolysis/step1_discovery_dea.r
# Purpose: STEP 1 — Discovery differential expression analysis
#          GSE5281, region-adjusted limma
# Input : data/matrix/GSE5281_series_matrix.txt
#         data/gpl/GPL570.soft (or .annot / .annot.gz)
# Output: outputs/step1_dea_full.csv
#         outputs/step1_dea_significant.csv
#         outputs/step1_metadata_clean.csv
#         outputs/plots/step1_volcano.png
# =============================================================

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(data.table); library(ggplot2); library(ggrepel)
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
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("=== STEP 1: DISCOVERY DEA ===\n\n")

# =============================================================
# 1. Load GSE5281
# =============================================================
cat("[1] Loading GSE5281...\n")
gse <- getGEO(filename = file.path(DATA_DIR, "GSE5281_series_matrix.txt"),
              GSEMatrix = TRUE, getGPL = FALSE)
expr_raw  <- exprs(gse)
pheno_raw <- pData(gse)
cat("  Raw:", nrow(expr_raw), "probes x", ncol(expr_raw), "samples\n")

# =============================================================
# 2. Clean disease labels (coalesce two columns)
# =============================================================
cat("\n[2] Cleaning disease labels...\n")
clean_str <- function(x) gsub("\\s+", " ", trimws(gsub("\u00a0", " ", as.character(x))))

lab_from <- function(x) {
  out <- rep(NA_character_, length(x))
  out[grepl("alzheimer", x, ignore.case = TRUE)] <- "AD"
  out[grepl("^normal$|control|non[- ]?dement", x, ignore.case = TRUE)] <- "Control"
  out
}
l1 <- lab_from(clean_str(pheno_raw[["disease state:ch1"]]))
l2 <- lab_from(clean_str(pheno_raw[["Disease State:ch1"]]))
pheno_raw$disease_state <- ifelse(!is.na(l1), l1, l2)

cat("  disease_state:\n")
print(table(pheno_raw$disease_state, useNA = "ifany"))

# =============================================================
# 3. Clean brain region
# =============================================================
cat("\n[3] Cleaning brain region...\n")
region_candidates <- c("Organ Region:ch1","organ region:ch1",
                       "characteristics_ch1.4","source_name_ch1","title")

canon_region <- function(v) {
  v_low <- tolower(v)
  out <- rep(NA_character_, length(v))
  out[grepl("entorhinal",                          v_low)] <- "Entorhinal Cortex"
  out[grepl("^hip|hippocamp",                      v_low)] <- "Hippocampus"
  out[grepl("medial temporal|\\bmtg\\b",           v_low)] <- "Medial Temporal Gyrus"
  out[grepl("posterior.*cing|\\bpc\\b|cingulate",  v_low)] <- "Posterior Cingulate"
  out[grepl("primary visual|\\bpvc\\b|visual cortex", v_low)] <- "Primary Visual Cortex"
  out[grepl("superior frontal|\\bsfg\\b",          v_low)] <- "Superior Frontal Gyrus"
  out
}

recover_region <- function(pd) {
  region <- rep(NA_character_, nrow(pd))
  for (col in region_candidates) {
    if (!col %in% colnames(pd)) next
    v <- clean_str(pd[[col]])
    v <- sub("^.*Organ Region:\\s*", "", v, ignore.case = TRUE)
    v <- sub("^brain,\\s*", "", v, ignore.case = TRUE)
    v <- sub("^brain\\s*", "", v, ignore.case = TRUE)
    v <- ifelse(grepl("^EC\\b",  v, ignore.case = TRUE), "Entorhinal Cortex", v)
    v <- ifelse(grepl("^HIP\\b", v, ignore.case = TRUE), "Hippocampus", v)
    v <- ifelse(grepl("^MTG\\b", v, ignore.case = TRUE), "Medial Temporal Gyrus", v)
    v <- ifelse(grepl("^PC\\b",  v, ignore.case = TRUE), "Posterior Cingulate", v)
    v <- ifelse(grepl("^PVC\\b", v, ignore.case = TRUE), "Primary Visual Cortex", v)
    v <- ifelse(grepl("^SFG\\b", v, ignore.case = TRUE), "Superior Frontal Gyrus", v)
    v <- canon_region(v)
    fill <- is.na(region) & !is.na(v) & nzchar(v)
    region[fill] <- v[fill]
  }
  region
}
pheno_raw$brain_region <- recover_region(pheno_raw)

cat("  brain_region:\n")
print(table(pheno_raw$brain_region, pheno_raw$disease_state, useNA = "ifany"))

# =============================================================
# 4. Keep samples with both labels
# =============================================================
keep <- !is.na(pheno_raw$disease_state) & !is.na(pheno_raw$brain_region)
pheno <- pheno_raw[keep, ]
expr  <- expr_raw[, keep]
cat("\n[4] Kept", ncol(expr), "samples\n")

# =============================================================
# 5. Log2 transform (if needed)
# =============================================================
cat("\n[5] Checking expression scale...\n")
cat("  Range:", round(min(expr, na.rm = TRUE), 2), "-",
    round(max(expr, na.rm = TRUE), 2), "\n")
if (max(expr, na.rm = TRUE) > 100) {
  expr <- log2(expr + 1)
  cat("  Applied log2(x+1). New range:",
      round(min(expr, na.rm = TRUE), 2), "-",
      round(max(expr, na.rm = TRUE), 2), "\n")
} else {
  cat("  Already log-scaled; no transform applied.\n")
}

# =============================================================
# 6. Probe -> gene symbol
# =============================================================
cat("\n[6] Mapping probes to gene symbols...\n")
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
gpl_candidates <- c("GPL570.annot.gz","GPL570.annot",
                    "GPL570.soft.gz","GPL570.soft",
                    "GPL570.txt.gz","GPL570.txt")
gpl_file <- NULL
for (f in gpl_candidates) {
  p <- file.path(GPL_DIR, f)
  if (file.exists(p)) { gpl_file <- p; break }
}
if (is.null(gpl_file)) stop("No GPL570 annotation file found in ", GPL_DIR)
cat("  Using annotation:", basename(gpl_file), "\n")

gpl <- read_gpl(gpl_file)
sym_col <- grep("Gene.?symbol|^Symbol$", colnames(gpl),
                ignore.case = TRUE, value = TRUE)[1]
id_col  <- intersect(c("ID","ID_REF","Probe_Id","probe_id"), colnames(gpl))[1]
if (is.na(sym_col) || is.na(id_col)) stop("GPL missing ID/symbol columns")

gpl_map <- data.frame(probe_id = as.character(gpl[[id_col]]),
                      symbol   = as.character(gpl[[sym_col]]),
                      stringsAsFactors = FALSE)
gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                   gpl_map$symbol != "" & gpl_map$symbol != "---", ]
cat("  Probes with gene symbol:", nrow(gpl_map), "\n")

# Collapse probes: keep probe with highest mean expression per gene
sample_cols <- colnames(expr)
expr_df <- as.data.frame(expr)
expr_df$probe_id <- rownames(expr_df)
expr_df <- merge(gpl_map, expr_df, by = "probe_id")
expr_df$mean_expr <- rowMeans(expr_df[, sample_cols], na.rm = TRUE)
expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
expr_df <- expr_df[!duplicated(expr_df$symbol), ]
expr_gene <- as.matrix(expr_df[, sample_cols])
rownames(expr_gene) <- expr_df$symbol
cat("  Gene-level matrix:", nrow(expr_gene), "genes x", ncol(expr_gene), "samples\n")

# =============================================================
# 7. Align phenotype to expression
# =============================================================
pheno <- pheno[colnames(expr_gene), , drop = FALSE]
if (!identical(rownames(pheno), colnames(expr_gene))) {
  rownames(pheno) <- pheno$geo_accession
  pheno <- pheno[colnames(expr_gene), , drop = FALSE]
}
pheno$disease_state <- factor(pheno$disease_state, levels = c("Control", "AD"))
pheno$brain_region  <- factor(pheno$brain_region)
stopifnot(nrow(pheno) == ncol(expr_gene))
stopifnot(!any(is.na(pheno$disease_state)))
stopifnot(!any(is.na(pheno$brain_region)))

# Save cleaned metadata for later steps
meta_out <- pheno[, c("geo_accession","disease_state","brain_region")]
write.csv(meta_out, file.path(OUT_DIR, "step1_metadata_clean.csv"),
          row.names = FALSE)

# =============================================================
# 8. limma DEA with region covariate
# =============================================================
cat("\n[7] Running limma (~ brain_region + disease_state)...\n")
design <- model.matrix(~ brain_region + disease_state, data = pheno)
cat("  Design columns:\n")
print(colnames(design))
stopifnot(nrow(design) == ncol(expr_gene))

fit <- lmFit(expr_gene, design)
fit <- eBayes(fit)
tt  <- topTable(fit, coef = "disease_stateAD", number = Inf, sort.by = "P")
tt$gene <- rownames(tt)
tt <- tt[, c("gene","logFC","AveExpr","t","P.Value","adj.P.Val","B")]

cat("  Significant (adj.P < 0.05):", sum(tt$adj.P.Val < 0.05), "\n")
cat("  |logFC| > 1 & adj.P < 0.05:", sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1), "\n")

# Full table
write.csv(tt, file.path(OUT_DIR, "step1_dea_full.csv"), row.names = FALSE)

# Significant subset (for downstream steps)
sig <- tt[tt$adj.P.Val < 0.05, ]
write.csv(sig, file.path(OUT_DIR, "step1_dea_significant.csv"), row.names = FALSE)

cat("\n  Top 20 genes by P-value:\n")
print(head(tt[, c("gene","logFC","t","P.Value","adj.P.Val")], 20))

# =============================================================
# 9. Volcano plot
# =============================================================
cat("\n[8] Plotting volcano...\n")
tt$sig <- "NS"
tt$sig[tt$adj.P.Val < 0.05 & tt$logFC >  1] <- "UP"
tt$sig[tt$adj.P.Val < 0.05 & tt$logFC < -1] <- "DOWN"
tt$sig <- factor(tt$sig, levels = c("UP","DOWN","NS"))

top_lab <- tt[tt$sig != "NS", ]
top_lab <- top_lab[order(top_lab$P.Value), ][1:20, ]

p <- ggplot(tt, aes(logFC, -log10(P.Value), color = sig)) +
  geom_point(alpha = 0.5, size = 0.9) +
  scale_color_manual(values = c(UP = "#d73027", DOWN = "#4575b4", NS = "grey75")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_text_repel(data = top_lab, aes(label = gene),
                  size = 2.6, max.overlaps = 30, show.legend = FALSE) +
  labs(title = "Step 1 Discovery DEA — GSE5281 (region-adjusted)",
       subtitle = paste0("UP=", sum(tt$sig=="UP"),
                         "  DOWN=", sum(tt$sig=="DOWN"),
                         "  (adj.P<0.05 & |logFC|>1)"),
       x = "log2 fold change (AD / Control)",
       y = "-log10 P-value") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")

png(file.path(PLOT_DIR, "step1_volcano.png"),
    width = 9*150, height = 6.5*150, res = 150)
print(p)
dev.off()
cat("  saved: step1_volcano.png\n")

# =============================================================
# 10. Summary
# =============================================================
cat("\n=== STEP 1 COMPLETE ===\n")
cat("  Discovery cohort: GSE5281\n")
cat("  Samples used:", ncol(expr_gene), "\n")
cat("  Genes tested:", nrow(tt), "\n")
cat("  DE genes (adj.P<0.05):", sum(tt$adj.P.Val < 0.05), "\n")
cat("  Strong DE (|logFC|>1):", sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1), "\n")
cat("\n  Saved:\n")
for (f in c("step1_dea_full.csv","step1_dea_significant.csv",
            "step1_metadata_clean.csv","plots/step1_volcano.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("    %-32s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}