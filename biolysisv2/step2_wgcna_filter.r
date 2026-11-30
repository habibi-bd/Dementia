# =============================================================
# Script: biolysis/step2_wgcna_filter.r
# Purpose: STEP 2 — WGCNA on ALL genes, then intersect with DE
# Input : outputs/step1_dea_full.csv
#         outputs/step1_dea_significant.csv
#         outputs/step1_metadata_clean.csv
#         data/matrix/GSE5281_series_matrix.txt
#         data/gpl/GPL570.soft
# Output: outputs/step2_wgcna_modules.csv
#         outputs/step2_candidate_genes.csv
#         outputs/step2_module_trait.csv
#         outputs/plots/step2_module_trait.png
#         outputs/plots/step2_de_vs_hub.png
# =============================================================

suppressPackageStartupMessages({
  library(WGCNA); library(data.table); library(ggplot2); library(dplyr)
  library(GEOquery); library(Biobase)
})
options(stringsAsFactors = FALSE)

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

cat("=== STEP 2: WGCNA FILTER (corrected) ===\n\n")

# =============================================================
# 1. Load Step 1 outputs
# =============================================================
cat("[1] Loading Step 1 outputs...\n")
dea     <- read.csv(file.path(OUT_DIR, "step1_dea_full.csv"))
dea_sig <- read.csv(file.path(OUT_DIR, "step1_dea_significant.csv"))
meta    <- read.csv(file.path(OUT_DIR, "step1_metadata_clean.csv"))

# =============================================================
# 2. Rebuild gene expression matrix
# =============================================================
cat("\n[2] Rebuilding gene expression matrix...\n")
gse <- getGEO(filename = file.path(DATA_DIR, "GSE5281_series_matrix.txt"),
              GSEMatrix = TRUE, getGPL = FALSE)
expr_raw <- log2(exprs(gse) + 1)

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
gpl <- read_gpl(file.path(GPL_DIR, "GPL570.soft"))
sym_col <- grep("Gene.?symbol|^Symbol$", colnames(gpl),
                ignore.case = TRUE, value = TRUE)[1]
gpl_map <- data.frame(probe_id = as.character(gpl$ID),
                      symbol   = as.character(gpl[[sym_col]]),
                      stringsAsFactors = FALSE)
gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                   gpl_map$symbol != "" & gpl_map$symbol != "---", ]

sample_cols <- colnames(expr_raw)
expr_df <- as.data.frame(expr_raw)
expr_df$probe_id <- rownames(expr_df)
expr_df <- merge(gpl_map, expr_df, by = "probe_id")
expr_df$mean_expr <- rowMeans(expr_df[, sample_cols], na.rm = TRUE)
expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
expr_df <- expr_df[!duplicated(expr_df$symbol), ]
expr_gene <- as.matrix(expr_df[, sample_cols])
rownames(expr_gene) <- expr_df$symbol
cat("  Gene matrix:", nrow(expr_gene), "genes x", ncol(expr_gene), "samples\n")

meta <- meta[match(colnames(expr_gene), meta$geo_accession), ]
stopifnot(all(meta$geo_accession == colnames(expr_gene)))
meta$disease_state <- factor(meta$disease_state, levels = c("Control","AD"))
meta$brain_region  <- factor(meta$brain_region)

# =============================================================
# 3. WGCNA on ALL genes (not just DE genes — this is the fix)
# =============================================================
cat("\n[3] Preparing WGCNA input (all variable genes)...\n")
vars <- apply(expr_gene, 1, var)
keep_genes <- names(sort(vars, decreasing = TRUE))[1:min(15000, length(vars))]
datExpr <- t(expr_gene[keep_genes, ])
cat("  WGCNA input:", nrow(datExpr), "samples x", ncol(datExpr), "genes\n")

# =============================================================
# 4. Soft-threshold
# =============================================================
cat("\n[4] Selecting soft-thresholding power...\n")
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed",
                         verbose = 0)
softPower <- sft$powerEstimate
if (is.na(softPower)) softPower <- 12
cat("  Selected power:", softPower, "\n")

# =============================================================
# 5. Build network
# =============================================================
cat("\n[5] Building co-expression network...\n")
net <- blockwiseModules(
  datExpr,
  power            = softPower,
  networkType      = "signed",
  TOMType          = "signed",
  minModuleSize    = 30,
  mergeCutHeight   = 0.25,
  reassignThreshold = 0,
  numericLabels    = FALSE,
  pamRespectsDendro = FALSE,
  deepSplit        = 2,
  verbose          = 0
)
moduleColors <- net$colors
MEs          <- net$MEs
cat("\n  Modules detected:\n")
print(table(moduleColors))

# =============================================================
# 6. Module-trait correlation
# =============================================================
cat("\n[6] Correlating modules with AD status...\n")
trait_df <- data.frame(
  AD = as.numeric(meta$disease_state == "AD"),
  row.names = rownames(meta)
)
moduleTraitCor  <- cor(MEs, trait_df, use = "p")
moduleTraitPval <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

ad_cor <- data.frame(
  module = rownames(moduleTraitCor),
  r      = moduleTraitCor[, "AD"],
  p      = moduleTraitPval[, "AD"]
)
ad_cor <- ad_cor[ad_cor$module != "MEgrey", ]
ad_cor <- ad_cor[order(-abs(ad_cor$r)), ]
cat("\n  Module-AD correlations (excluding grey):\n")
print(ad_cor)

write.csv(data.frame(module = rownames(moduleTraitCor),
                     moduleTraitCor, check.names = FALSE),
          file.path(OUT_DIR, "step2_module_trait.csv"), row.names = FALSE)

# =============================================================
# 7. Identify hubs in best AD module (excluding grey)
# =============================================================
cat("\n[7] Identifying hubs in best AD module...\n")
best_mod_me    <- ad_cor$module[1]
best_mod_color <- sub("^ME", "", best_mod_me)
cat("  Best AD module:", best_mod_color,
    " r =", round(ad_cor$r[1], 3),
    " p =", signif(ad_cor$p[1], 3), "\n")

geneTraitSig <- as.numeric(cor(datExpr, trait_df$AD, use = "p"))
names(geneTraitSig) <- colnames(datExpr)

geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership),
                                           nrow(datExpr)))

in_mod <- moduleColors == best_mod_color
cat("  Genes in module", best_mod_color, ":", sum(in_mod), "\n")

hub <- data.frame(
  gene   = colnames(datExpr)[in_mod],
  module = best_mod_color,
  kME    = geneModuleMembership[in_mod, best_mod_me],
  kME_p  = MMPvalue[in_mod, best_mod_me],
  GS_AD  = geneTraitSig[in_mod],
  stringsAsFactors = FALSE
)
hub <- hub[order(-hub$kME), ]
hub$rank <- seq_len(nrow(hub))

# =============================================================
# 8. Intersect hub genes with DE genes (the correct filter)
# =============================================================
cat("\n[8] Intersecting hub genes with DE results...\n")
hub_de <- merge(hub, dea, by = "gene", suffixes = c("_hub","_dea"))
hub_de <- hub_de[order(-hub_de$kME), ]

# Candidate criteria: hub in AD module AND significant DE AND strong effect
candidates <- hub_de[
  hub_de$adj.P.Val < 0.05 &
  abs(hub_de$logFC) > 1 &
  hub_de$kME > 0.7,
]
cat("  Candidate genes (DE + hub + kME>0.7):", nrow(candidates), "\n")

candidates_weak <- hub_de[
  hub_de$adj.P.Val < 0.05 &
  abs(hub_de$logFC) > 1 &
  hub_de$kME > 0.5,
]
cat("  Candidate genes (DE + hub + kME>0.5):", nrow(candidates_weak), "\n")

# If no candidates at strict threshold, fall back to kME>0.5
if (nrow(candidates) == 0) {
  cat("  WARNING: No genes passed kME>0.7. Using kME>0.5 as fallback.\n")
  candidates <- candidates_weak
}

write.csv(hub_de, file.path(OUT_DIR, "step2_wgcna_modules.csv"), row.names = FALSE)
write.csv(candidates, file.path(OUT_DIR, "step2_candidate_genes.csv"),
          row.names = FALSE)

cat("\n  Top 30 candidate genes:\n")
if (nrow(candidates) > 0) {
  print(head(candidates[, c("gene","module","kME","GS_AD",
                            "logFC","t","P.Value","adj.P.Val")], 30))
} else {
  cat("  No candidates found even at relaxed threshold.\n")
}

# =============================================================
# 9. Plots
# =============================================================
cat("\n[9] Plotting...\n")

png(file.path(PLOT_DIR, "step2_module_trait.png"),
    width = 7*150, height = 5*150, res = 150)
par(mar = c(6, 8, 3, 3))
labeledHeatmap(
  Matrix      = moduleTraitCor,
  xLabels     = colnames(trait_df),
  yLabels     = rownames(moduleTraitCor),
  ySymbols    = rownames(moduleTraitCor),
  colorLabels = FALSE,
  colors      = blueWhiteRed(50),
  textMatrix  = round(moduleTraitCor, 2),
  setStdMargins = FALSE,
  cex.text    = 0.7,
  zlim        = c(-1, 1),
  main        = "Module-AD relationship (all genes)"
)
dev.off()
cat("  saved: step2_module_trait.png\n")

if (nrow(hub_de) > 0) {
  hub_de$is_candidate <- hub_de$gene %in% candidates$gene
  p_scatter <- ggplot(hub_de, aes(x = -log10(adj.P.Val), y = kME,
                                  color = is_candidate)) +
    geom_point(alpha = 0.6, size = 1.2) +
    scale_color_manual(values = c("TRUE" = "#d73027", "FALSE" = "grey70"),
                       labels = c("FALSE" = "Not candidate", "TRUE" = "Candidate"),
                       name = "") +
    geom_hline(yintercept = 0.7, linetype = "dashed", color = "blue") +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "blue") +
    labs(title = "DE significance vs WGCNA hub status (all genes)",
         subtitle = "Candidates = high DE significance AND high kME",
         x = "-log10(adj.P) from DEA",
         y = "Module membership (kME)") +
    theme_bw(base_size = 11) +
    theme(legend.position = "top")
  png(file.path(PLOT_DIR, "step2_de_vs_hub.png"),
      width = 8*150, height = 6*150, res = 150)
  print(p_scatter)
  dev.off()
  cat("  saved: step2_de_vs_hub.png\n")
}

# =============================================================
# 10. Summary
# =============================================================
cat("\n=== STEP 2 COMPLETE ===\n")
cat("  WGCNA input genes (all variable):", ncol(datExpr), "\n")
cat("  Modules detected:", length(unique(moduleColors)), "\n")
cat("  Best AD module:", best_mod_color,
    " (r =", round(ad_cor$r[1], 3), ")\n")
cat("  Hub genes in best module:", sum(in_mod), "\n")
cat("  FINAL CANDIDATES:", nrow(candidates), "\n")
cat("\n  Saved:\n")
for (f in c("step2_wgcna_modules.csv",
            "step2_candidate_genes.csv",
            "step2_module_trait.csv",
            "plots/step2_module_trait.png",
            "plots/step2_de_vs_hub.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("    %-32s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}