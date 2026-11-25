# =============================================================
# Script: biolysis/07_wgcna.r
# Step 3: WGCNA — module detection + hub genes
# Input : outputs/03_gse5281_clean.rds, data/gpl/GPL570.soft
# Output: outputs/07_wgcna_modules.csv
#         outputs/07_wgcna_hub_genes.csv
#         outputs/07_module_trait.csv
#         outputs/plots/07_wgcna_dendrogram.png
#         outputs/plots/07_module_trait_heatmap.png
# =============================================================

# ---------- 0. Install if missing ----------
need <- c("WGCNA", "dynamicTreeCut", "flashClust")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install(miss, ask = FALSE, update = FALSE)
}

suppressPackageStartupMessages({
  library(WGCNA); library(data.table); library(ggplot2)
})
options(stringsAsFactors = FALSE)

# ---------- 1. Paths ----------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
GPL_DIR    <- file.path(SCRIPT_DIR, "..", "data", "gpl")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------- 2. Load expression + phenotype ----------
obj  <- readRDS(file.path(OUT_DIR, "03_gse5281_clean.rds"))
expr <- log2(obj$expr + 1)
pheno <- obj$pheno
if (!identical(rownames(pheno), pheno$geo_accession))
  rownames(pheno) <- pheno$geo_accession
pheno <- pheno[colnames(expr), ]
pheno$disease_state <- factor(pheno$disease_state, levels = c("Control","AD"))
pheno$brain_region  <- factor(pheno$brain_region)
cat("Loaded:", nrow(expr), "probes x", ncol(expr), "samples\n")

# ---------- 3. Probe → gene symbol ----------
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
gpl_file <- file.path(GPL_DIR, "GPL570.soft")
if (!file.exists(gpl_file)) gpl_file <- file.path(GPL_DIR, "GPL570.annot.gz")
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
cat("Gene-level matrix:", nrow(expr_gene), "genes x", ncol(expr_gene), "samples\n")

# ---------- 4. Variance filter ----------
vars <- apply(expr_gene, 1, var)
keep <- names(sort(vars, decreasing = TRUE))[1:min(15000, length(vars))]
datExpr <- t(expr_gene[keep, ])   # WGCNA wants samples x genes
cat("WGCNA input:", nrow(datExpr), "samples x", ncol(datExpr), "genes\n")

# ---------- 5. Soft-thresholding power ----------
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed",
                         verbose = 0)
sft_df <- data.frame(power = sft$powerEstimate,
                     fit   = sft$fitIndices[, "SFT.R.sq"])
print(sft$fitIndices[, c("Power", "SFT.R.sq", "slope", "mean.k.")])
softPower <- sft$powerEstimate
if (is.na(softPower)) softPower <- 6
cat("Selected soft-threshold power:", softPower, "\n")

# ---------- 6. Build network + detect modules ----------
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
geneTree     <- net$dendrograms[[1]]

cat("\nModules detected:\n"); print(table(moduleColors))

# ---------- 7. Module–trait correlation ----------
trait_df <- data.frame(
  AD         = as.numeric(pheno$disease_state == "AD"),
  row.names  = rownames(pheno)
)
# One-hot region columns
regions <- levels(pheno$brain_region)
for (r in regions) trait_df[[paste0("reg_", make.names(r))]] <-
  as.numeric(pheno$brain_region == r)

moduleTraitCor  <- cor(MEs, trait_df, use = "p")
moduleTraitPval <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

cat("\nModule-trait correlation (AD):\n")
ad_cor <- data.frame(module = rownames(moduleTraitCor),
                     cor    = moduleTraitCor[, "AD"],
                     p      = moduleTraitPval[, "AD"])
ad_cor <- ad_cor[order(-abs(ad_cor$cor)), ]
print(head(ad_cor, 10))

write.csv(data.frame(module = rownames(moduleTraitCor),
                     moduleTraitCor, check.names = FALSE),
          file.path(OUT_DIR, "07_module_trait.csv"), row.names = FALSE)

# ---------- 8. Gene significance (GS) + module membership (MM) ----------
geneTraitSig <- as.numeric(cor(datExpr, trait_df$AD, use = "p"))
names(geneTraitSig) <- colnames(datExpr)
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership),
                                           nrow(datExpr)))

# Pick strongest AD-associated module
best_mod <- ad_cor$module[1]
cat("\nBest AD-associated module:", best_mod,
    " r=", round(ad_cor$cor[1], 3),
    " p=", signif(ad_cor$p[1], 3), "\n")

# ---------- 9. Hub genes in best module ----------
# ---------- 9. Hub genes in best module ----------
best_mod_me    <- ad_cor$module[1]                # e.g. "MEyellow"
best_mod_color <- sub("^ME", "", best_mod_me)     # e.g. "yellow"

cat("\nBest AD-associated module:", best_mod_color,
    " r=", round(ad_cor$cor[1], 3),
    " p=", signif(ad_cor$p[1], 3), "\n")

in_mod <- moduleColors == best_mod_color
cat("Genes in module", best_mod_color, ":", sum(in_mod), "\n")
stopifnot(sum(in_mod) > 0)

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

# Full gene → module table
write.csv(data.frame(gene     = colnames(datExpr),
                     module   = moduleColors,
                     kME_best = geneModuleMembership[, best_mod_me],
                     GS_AD    = geneTraitSig),
          file.path(OUT_DIR, "07_wgcna_modules.csv"), row.names = FALSE)

# Hub genes in best module
write.csv(hub, file.path(OUT_DIR, "07_wgcna_hub_genes.csv"), row.names = FALSE)

cat("\nTop 20 hub genes in", best_mod_color, ":\n")
print(head(hub[, c("gene","kME","GS_AD")], 20))

# ---------- 10. Plots ----------
cat("\nGenerating plots...\n")

# (a) Dendrogram
png(file.path(PLOT_DIR, "07_wgcna_dendrogram.png"),
    width = 2000, height = 1000, res = 130)
plotDendroAndColors(geneTree,
                    moduleColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = paste0("Gene dendrogram (power=", softPower, ")"))
dev.off()
cat("  saved: 07_wgcna_dendrogram\n")

# (b) Module-trait heatmap (base WGCNA labeledHeatmap)
png(file.path(PLOT_DIR, "07_module_trait_heatmap.png"),
    width = 1400, height = 900, res = 130)
par(mar = c(6, 8.5, 3, 3))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = colnames(trait_df),
               yLabels = rownames(moduleTraitCor),
               ySymbols = rownames(moduleTraitCor),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = round(moduleTraitCor, 2),
               setStdMargins = FALSE,
               cex.text = 0.7,
               zlim = c(-1, 1),
               main = "Module–trait relationships")
dev.off()
cat("  saved: 07_module_trait_heatmap\n")

# (c) Hub gene kME vs GS scatter for the best module
p_scatter <- ggplot(hub, aes(kME, GS_AD)) +
  geom_point(alpha = 0.5, color = "#d73027") +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  labs(title = paste0("Hub genes — module ", best_mod_color),
       x = "Module membership (kME)", y = "Gene significance (cor with AD)") +
  theme_bw(base_size = 11)
ggsave(file.path(PLOT_DIR, "07_hub_kME_vs_GS.png"), p_scatter,
       width = 7, height = 6, dpi = 150, bg = "white")

cat("\nSaved files:\n")
for (f in c("07_wgcna_modules.csv","07_wgcna_hub_genes.csv","07_module_trait.csv"))
  cat(sprintf("  %-28s exists=%s size=%.1f KB\n", f,
              file.exists(file.path(OUT_DIR, f)),
              file.info(file.path(OUT_DIR, f))$size / 1024))