# =============================================================
# Script: biolysis/08_replication_gse1297.r
# Purpose: Replicate GSE5281 hub genes in independent GSE1297 cohort
# Input : data/matrix/GSE1297_series_matrix.txt
#         data/gpl/GPL96.annot  (or .soft)
#         outputs/07_wgcna_hub_genes.csv
# Output: outputs/08_gse1297_de.csv
#         outputs/08_replicated_hubs.csv
#         outputs/plots/08_replication_venn.png
# =============================================================

# ---------- Install missing packages FIRST ----------
pkgs <- c("GEOquery","Biobase","limma","data.table",
          "ggplot2","ggVennDiagram")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  biocon <- intersect(miss, c("GEOquery","Biobase","limma"))
  cran   <- setdiff(miss, biocon)
  if (length(cran))  install.packages(cran, repos = "https://cloud.r-project.org")
  if (length(biocon)) BiocManager::install(biocon, ask = FALSE, update = FALSE)
}

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(data.table); library(ggplot2); library(ggVennDiagram)
})

# ---------- Paths ----------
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

# ---------- 1. Load GSE1297 ----------
cat("[1] Loading GSE1297...\n")
gse <- getGEO(filename = file.path(DATA_DIR, "GSE1297_series_matrix.txt"),
              GSEMatrix = TRUE, getGPL = FALSE)
expr  <- exprs(gse)
pheno <- pData(gse)
cat("  Raw:", nrow(expr), "probes x", ncol(expr), "samples\n")
cat("  Value range:", round(min(expr, na.rm = TRUE),2), "-",
    round(max(expr, na.rm = TRUE),2), "\n")

# Inspect phenotype columns for disease label
cand <- grep("disease|diagnos|group|state|condition|status|title",
             colnames(pheno), ignore.case = TRUE, value = TRUE)
cat("  Candidate phenotype columns:\n")
for (c in cand) {
  vals <- unique(pheno[[c]])
  if (length(vals) <= 10) {
    cat("   ", c, "->", paste(head(vals, 10), collapse = " | "), "\n")
  }
}

# ---------- 2. Clean disease state ----------
clean_str <- function(x) gsub("\\s+", " ", trimws(gsub("\u00a0", " ", as.character(x))))

find_disease <- function(pd) {
  # Look for a column whose values reduce to {AD, Control}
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
det <- find_disease(pheno)
if (is.null(det)) stop("Could not find a disease column in GSE1297 phenotype")
pheno$disease_state <- det$labels
cat("[2] Disease column:", det$col, "\n")
print(table(pheno$disease_state, useNA = "ifany"))
keep <- !is.na(pheno$disease_state)
expr  <- expr[,  keep]
pheno <- pheno[keep, ]

# ---------- 3. Log2 if needed ----------
if (max(expr, na.rm = TRUE) > 100) {
  expr <- log2(expr + 1)
  cat("[3] Log2(x+1) applied. Range:",
      round(min(expr, na.rm = TRUE),2), "-",
      round(max(expr, na.rm = TRUE),2), "\n")
} else {
  cat("[3] Already log-scaled\n")
}

# ---------- 4. Probe -> gene (GPL96) ----------
cat("[4] Mapping probes to gene symbols...\n")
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
gpl_cands <- c("GPL96.annot.gz","GPL96.annot","GPL96.soft.gz",
               "GPL96.soft","GPL96.txt.gz","GPL96.txt")
gpl_file <- NULL
for (f in gpl_cands) {
  p <- file.path(GPL_DIR, f); if (file.exists(p)) { gpl_file <- p; break }
}
if (is.null(gpl_file)) { print(list.files(GPL_DIR)); stop("No GPL96 file") }
cat("  Using:", basename(gpl_file), "\n")

gpl <- read_gpl(gpl_file)
sym_col <- grep("Gene.?symbol|^Symbol$", colnames(gpl),
                ignore.case = TRUE, value = TRUE)[1]
gpl_map <- data.frame(probe_id = gpl$ID, symbol = gpl[[sym_col]],
                      stringsAsFactors = FALSE)
gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                   gpl_map$symbol != "" & gpl_map$symbol != "---", ]

expr_df <- as.data.frame(expr); expr_df$probe_id <- rownames(expr_df)
expr_df <- merge(gpl_map, expr_df, by = "probe_id")
expr_df$mean_expr <- rowMeans(expr_df[, colnames(expr)], na.rm = TRUE)
expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
expr_df <- expr_df[!duplicated(expr_df$symbol), ]
expr_gene <- as.matrix(expr_df[, colnames(expr)])
rownames(expr_gene) <- expr_df$symbol
cat("  Gene-level matrix:", nrow(expr_gene), "genes x", ncol(expr_gene), "samples\n")

# ---------- 5. limma DEA ----------
cat("[5] Running limma DEA...\n")
pheno$disease_state <- factor(pheno$disease_state, levels = c("Control","AD"))
design <- model.matrix(~ disease_state, data = pheno)
fit    <- eBayes(lmFit(expr_gene, design))
tt     <- topTable(fit, coef = "disease_stateAD", number = Inf, sort.by = "P")
tt$gene <- rownames(tt)
tt <- tt[, c("gene", setdiff(colnames(tt), "gene"))]

cat("  Significant genes (adj.P<0.05):", sum(tt$adj.P.Val < 0.05), "\n")
cat("  |logFC|>1 + adj.P<0.05       :",
    sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1), "\n")

write.csv(tt, file.path(OUT_DIR, "08_gse1297_de.csv"), row.names = FALSE)

# ---------- 6. Replicate GSE5281 hub genes ----------
cat("[6] Checking hub gene replication...\n")
hub <- read.csv(file.path(OUT_DIR, "07_wgcna_hub_genes.csv"))
cat("  GSE5281 hub genes (yellow module):", nrow(hub), "\n")

merged <- merge(hub, tt, by = "gene", suffixes = c("_GSE5281","_GSE1297"))
cat("  Hub genes found in GSE1297:", nrow(merged), "\n")

# Guard against zero-row merge (shouldn't happen, but safe)
if (nrow(merged) == 0) {
  stop("No hub genes found in GSE1297 — check symbol mapping / gene names")
}

# Direction consistency
merged$same_direction <- sign(merged$GS_AD) == sign(merged$logFC)
cat("  Same direction as GSE5281:", sum(merged$same_direction, na.rm = TRUE),
    "/", nrow(merged), "\n")

# Replication tiering — GSE1297 is underpowered, so use 3 tiers
merged$repl_tier <- "none"
merged$repl_tier[merged$same_direction] <- "direction_only"
merged$repl_tier[merged$same_direction & merged$P.Value < 0.05]     <- "nominal_p"
merged$repl_tier[merged$same_direction & merged$adj.P.Val < 0.05]   <- "FDR"

cat("  Replication tiers:\n")
print(table(merged$repl_tier))

# Combined evidence score — uses actual column names that exist
merged$combined_score <-
  merged$kME * abs(merged$GS_AD) +                 # GSE5281 hub evidence
  -log10(merged$P.Value + 1e-300) * as.numeric(merged$same_direction)  # GSE1297 evidence

merged <- merged[order(-merged$combined_score), ]
write.csv(merged, file.path(OUT_DIR, "08_replicated_hubs.csv"), row.names = FALSE)

# Report top by tier
cat("\n  Tier = FDR (strongest replication):\n")
fdr_hits <- merged[merged$repl_tier == "FDR", ]
if (nrow(fdr_hits)) print(head(fdr_hits[, c("gene","module","kME","GS_AD",
                                            "logFC","P.Value","adj.P.Val")], 15))

cat("\n  Tier = nominal_p (p<0.05, same direction):\n")
nom_hits <- merged[merged$repl_tier == "nominal_p", ]
if (nrow(nom_hits)) print(head(nom_hits[, c("gene","kME","GS_AD",
                                            "logFC","P.Value")], 20))

cat("\n  Tier = direction_only (top 20 by combined_score):\n")
dir_hits <- merged[merged$repl_tier == "direction_only", ]
if (nrow(dir_hits)) print(head(dir_hits[, c("gene","kME","GS_AD",
                                            "logFC","P.Value")], 20))


# ---------- 7. Replication summary bar plot ----------
cat("[7] Drawing replication summary...\n")
g5281_sig <- read.csv(file.path(OUT_DIR, "04_limma_results.csv"))
g5281_sig <- g5281_sig[g5281_sig$adj.P.Val < 0.05, "gene"]
g1297_sig <- tt[tt$P.Value < 0.05, "gene"]
hubs      <- hub$gene

# Overlap counts
n_5281 <- length(g5281_sig)
n_1297 <- length(g1297_sig)
n_hub  <- length(hubs)
n_hub_in_1297    <- sum(hubs %in% tt$gene)
n_hub_sig_1297   <- sum(hubs %in% g1297_sig)
n_5281_and_1297  <- length(intersect(g5281_sig, g1297_sig))

bar_df <- data.frame(
  category = c("GSE5281 DE", "GSE1297 DE (nominal)",
               "Hub genes", "Hubs found in GSE1297",
               "Hubs nominally DE in GSE1297",
               "DE in BOTH datasets"),
  count    = c(n_5281, n_1297, n_hub,
               n_hub_in_1297, n_hub_sig_1297, n_5281_and_1297),
  stringsAsFactors = FALSE
)
bar_df$category <- factor(bar_df$category, levels = bar_df$category)

p_bar <- ggplot(bar_df, aes(x = category, y = count, fill = category)) +
  geom_col() +
  geom_text(aes(label = count), vjust = -0.4, size = 3.5) +
  scale_fill_brewer(palette = "Set2") +
  labs(title = "Replication summary: GSE5281 → GSE1297",
       x = NULL, y = "Number of genes") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "none")
ggsave(file.path(PLOT_DIR, "08_replication_summary.png"), p_bar,
       width = 9, height = 5.5, dpi = 150, bg = "white")
ggsave(file.path(PLOT_DIR, "08_replication_summary.pdf"), p_bar,
       width = 9, height = 5.5, bg = "white")

# Tier counts as a second plot
tier_df <- as.data.frame(table(merged$repl_tier))
colnames(tier_df) <- c("tier", "count")
tier_df$tier <- factor(tier_df$tier,
                       levels = c("FDR","nominal_p","direction_only","none"))
p_tier <- ggplot(tier_df, aes(x = tier, y = count, fill = tier)) +
  geom_col() +
  geom_text(aes(label = count), vjust = -0.4, size = 3.5) +
  scale_fill_manual(values = c(FDR = "#1a9850",
                               nominal_p = "#fee08b",
                               direction_only = "#fc8d59",
                               none = "grey75")) +
  labs(title = "Hub gene replication tiers (GSE1297)",
       x = "Tier", y = "Number of hub genes") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")
ggsave(file.path(PLOT_DIR, "08_replication_tiers.png"), p_tier,
       width = 7, height = 5, dpi = 150, bg = "white")

# ---------- 8. Summary ----------
cat("\nSaved files:\n")
for (f in c("08_gse1297_de.csv", "08_replicated_hubs.csv")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-30s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}
cat("\nSummary:",
    sum(merged$repl_tier == "FDR"),       "FDR-replicated,",
    sum(merged$repl_tier == "nominal_p"), "nominal-p-replicated,",
    sum(merged$repl_tier == "direction_only"), "direction-only,",
    "out of", nrow(hub), "hub genes\n")