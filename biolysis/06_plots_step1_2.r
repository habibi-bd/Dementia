# =============================================================
# Script: biolysis/06_plots_step1_2.r
# Purpose: All plots for Step 1 (DEA) + Step 2 (Enrichment)
# Output : outputs/plots/*.png (and .pdf)
# =============================================================

suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(pheatmap)
  library(dplyr);   library(tidyr);   library(RColorBrewer)
  library(ggpubr)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

save_plot <- function(p, name, w = 8, h = 6) {
  ggsave(file.path(PLOT_DIR, paste0(name, ".png")), p,
         width = w, height = h, dpi = 150, bg = "white")
  ggsave(file.path(PLOT_DIR, paste0(name, ".pdf")), p,
         width = w, height = h, bg = "white")
  cat("  saved:", name, "\n")
}

# ---------- Load data ----------
tt         <- read.csv(file.path(OUT_DIR, "04_limma_results.csv"))
tt_region  <- read.csv(file.path(OUT_DIR, "04_limma_by_region.csv"))
obj        <- readRDS(file.path(OUT_DIR, "03_gse5281_clean.rds"))
expr_log   <- log2(obj$expr + 1)
pheno      <- obj$pheno
if (!identical(rownames(pheno), pheno$geo_accession))
  rownames(pheno) <- pheno$geo_accession
pheno <- pheno[colnames(expr_log), ]
pheno$disease_state <- factor(pheno$disease_state, levels = c("Control","AD"))
pheno$brain_region  <- factor(pheno$brain_region)

cat("Loaded:", nrow(tt), "pooled genes,",
    nrow(tt_region), "per-region rows,",
    ncol(expr_log), "samples\n\n")

# =============================================================
# 1. VOLCANO — pooled
# =============================================================
cat("[1] Pooled volcano\n")
tt$sig <- "NS"
tt$sig[tt$adj.P.Val < 0.05 & tt$logFC >  1] <- "UP"
tt$sig[tt$adj.P.Val < 0.05 & tt$logFC < -1] <- "DOWN"
tt$sig <- factor(tt$sig, levels = c("UP","DOWN","NS"))

top_lab <- tt %>%
  filter(sig != "NS") %>%
  group_by(sig) %>%
  arrange(P.Value) %>%
  slice_head(n = 10) %>% ungroup()

p_volc <- ggplot(tt, aes(logFC, -log10(P.Value), color = sig)) +
  geom_point(alpha = 0.55, size = 0.9) +
  scale_color_manual(values = c(UP="#d73027", DOWN="#4575b4", NS="grey75")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_text_repel(data = top_lab, aes(label = gene),
                  size = 2.6, max.overlaps = 30, show.legend = FALSE) +
  labs(title = "Volcano — AD vs Control (region-adjusted, pooled)",
       subtitle = paste0("UP=", sum(tt$sig=="UP"),
                         "  DOWN=", sum(tt$sig=="DOWN"),
                         "  (adj.P<0.05 & |logFC|>1)"),
       x = "log2 fold change (AD / Control)",
       y = "-log10 P-value") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")
save_plot(p_volc, "01_volcano_pooled", 8, 6.5)

# =============================================================
# 2. VOLCANO — per region (6 panels)
# =============================================================
cat("[2] Per-region volcano grid\n")
tr <- tt_region
tr$sig <- "NS"
tr$sig[tr$adj.P.Val < 0.05 & tr$logFC >  1] <- "UP"
tr$sig[tr$adj.P.Val < 0.05 & tr$logFC < -1] <- "DOWN"
tr$sig <- factor(tr$sig, levels = c("UP","DOWN","NS"))

p_reg <- ggplot(tr, aes(logFC, -log10(P.Value), color = sig)) +
  geom_point(alpha = 0.4, size = 0.6) +
  scale_color_manual(values = c(UP="#d73027", DOWN="#4575b4", NS="grey75")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  facet_wrap(~ brain_region, ncol = 3) +
  labs(title = "Volcano per brain region",
       x = "log2 fold change", y = "-log10 P-value") +
  theme_bw(base_size = 10) +
  theme(legend.position = "top")
save_plot(p_reg, "02_volcano_per_region", 12, 7)

# =============================================================
# 3. HEATMAP — top 50 DE genes
# =============================================================
cat("[3] Heatmap of top 50 DE genes\n")
top50 <- tt %>%
  filter(adj.P.Val < 0.05) %>%
  arrange(P.Value) %>%
  slice_head(n = 50) %>% pull(gene)

# Need gene symbols in expression — recompute from 03 with GPL annotation
suppressPackageStartupMessages(library(data.table))
gpl_file <- file.path(SCRIPT_DIR, "..", "data", "gpl", "GPL570.soft")
if (!file.exists(gpl_file))
  gpl_file <- file.path(SCRIPT_DIR, "..", "data", "gpl", "GPL570.annot.gz")
read_gpl <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  if (any(grepl("!platform_table_begin", lines))) {
    s <- grep("!platform_table_begin", lines)+1; e <- grep("!platform_table_end", lines)-1
    lines <- lines[s:e]
  } else {
    s <- grep("^ID\t", lines)[1]; if (!is.na(s)) lines <- lines[s:length(lines)]
  }
  fread(text = lines, sep = "\t", header = TRUE, data.table = FALSE,
        quote = "", showProgress = FALSE)
}
gpl <- read_gpl(gpl_file)
sym_col <- grep("Gene.?symbol|^Symbol$", colnames(gpl), ignore.case = TRUE, value=TRUE)[1]
gpl_map <- data.frame(probe_id = gpl$ID, symbol = gpl[[sym_col]],
                      stringsAsFactors = FALSE)
gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
gpl_map <- gpl_map[!is.na(gpl_map$symbol) & gpl_map$symbol != "" & gpl_map$symbol != "---", ]

expr_df <- as.data.frame(expr_log); expr_df$probe_id <- rownames(expr_df)
expr_df <- merge(gpl_map, expr_df, by = "probe_id")
expr_df$mean_expr <- rowMeans(expr_df[, colnames(expr_log)], na.rm = TRUE)
expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr), ]
expr_df <- expr_df[!duplicated(expr_df$symbol), ]
expr_gene <- as.matrix(expr_df[, colnames(expr_log)])
rownames(expr_gene) <- expr_df$symbol

top50 <- intersect(top50, rownames(expr_gene))
hm_mat <- expr_gene[top50, ]
hm_z   <- t(scale(t(hm_mat)))

annot_col <- data.frame(
  Region  = pheno$brain_region,
  Disease = pheno$disease_state,
  row.names = colnames(hm_z)
)
ann_colors <- list(
  Disease = c(Control = "#4575b4", AD = "#d73027"),
  Region  = setNames(brewer.pal(6, "Set2"), levels(pheno$brain_region))
)

png(file.path(PLOT_DIR, "03_heatmap_top50.png"), width = 1800, height = 1400, res = 150)
pheatmap(hm_z,
         annotation_col = annot_col,
         annotation_colors = ann_colors,
         cluster_cols = TRUE, cluster_rows = TRUE,
         show_colnames = FALSE, fontsize_row = 7,
         color = colorRampPalette(c("#4575b4","white","#d73027"))(100),
         main = "Top 50 DE genes (z-scored log2 expression)")
dev.off()
cat("  saved: 03_heatmap_top50\n")

# =============================================================
# 4. SAMPLE CORRELATION HEATMAP
# =============================================================
cat("[4] Sample-sample Spearman correlation\n")
cor_mat <- cor(expr_gene, method = "spearman")
# Downsample to 1000 most variable genes for speed/visual clarity
vars <- apply(expr_gene, 1, var)
top1000 <- names(sort(vars, decreasing = TRUE))[1:1000]
cor_mat <- cor(expr_gene[top1000, ], method = "spearman")

png(file.path(PLOT_DIR, "04_sample_correlation.png"), width = 1800, height = 1600, res = 150)
pheatmap(cor_mat,
         annotation_col = annot_col,
         annotation_row = annot_col,
         annotation_colors = ann_colors,
         show_rownames = FALSE, show_colnames = FALSE,
         color = colorRampPalette(c("white","#feb24c","#d73027"))(100),
         main = "Sample-sample Spearman correlation (top 1000 variable genes)")
dev.off()
cat("  saved: 04_sample_correlation\n")

# =============================================================
# 5. PCA (2 panels)
# =============================================================
cat("[5] PCA\n")
pca <- prcomp(t(expr_gene[top1000, ]), scale. = TRUE)
var_exp <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pca_df <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2],
                     Disease = pheno$disease_state,
                     Region  = pheno$brain_region)

p_pca_dis <- ggplot(pca_df, aes(PC1, PC2, color = Disease)) +
  geom_point(size = 2.2, alpha = 0.85) +
  stat_ellipse(level = 0.68, linetype = "dashed") +
  scale_color_manual(values = c(Control = "#4575b4", AD = "#d73027")) +
  labs(title = "PCA — colored by disease",
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)")) +
  theme_bw(base_size = 11)

p_pca_reg <- ggplot(pca_df, aes(PC1, PC2, color = Region)) +
  geom_point(size = 2.2, alpha = 0.85) +
  scale_color_brewer(palette = "Set2") +
  labs(title = "PCA — colored by brain region",
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)")) +
  theme_bw(base_size = 11) + theme(legend.position = "right")

p_pca <- ggarrange(p_pca_dis, p_pca_reg, ncol = 2, common.legend = FALSE)
save_plot(p_pca, "05_PCA", 12, 5.5)

# =============================================================
# 6. Boxplots — top 10 DE genes by region x disease
# =============================================================
cat("[6] Boxplots top 10 genes\n")
top10 <- tt %>% filter(adj.P.Val < 0.05) %>%
  arrange(P.Value) %>% slice_head(n = 10) %>% pull(gene)
top10 <- intersect(top10, rownames(expr_gene))

box_df <- as.data.frame(t(expr_gene[top10, ]))
box_df$Sample  <- rownames(box_df)
box_df$Disease <- pheno[rownames(box_df), "disease_state"]
box_df$Region  <- pheno[rownames(box_df), "brain_region"]
box_long <- pivot_longer(box_df, cols = all_of(top10),
                         names_to = "Gene", values_to = "Expr")

p_box <- ggplot(box_long, aes(Disease, Expr, fill = Disease)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85) +
  facet_grid(Gene ~ Region, scales = "free_y") +
  scale_fill_manual(values = c(Control = "#4575b4", AD = "#d73027")) +
  labs(title = "Top 10 DE genes: expression by region × disease",
       y = "log2 expression") +
  theme_bw(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top")
save_plot(p_box, "06_boxplot_top10", 14, 14)

# =============================================================
# 7. ORA bar plots
# =============================================================
cat("[7] ORA bar plots\n")
make_ora_bar <- function(csv, tag) {
  df <- read.csv(file.path(OUT_DIR, csv))
  if (nrow(df) == 0) return(NULL)
  df <- df %>% arrange(p.adjust) %>% slice_head(n = 15) %>%
    mutate(label = paste0(category, ": ", Description),
           label = factor(label, levels = rev(label)))
  ggplot(df, aes(x = -log10(p.adjust), y = label, fill = category)) +
    geom_col() +
    labs(title = paste0("ORA — ", tag),
         x = "-log10 adj.P", y = NULL) +
    theme_bw(base_size = 10) + theme(legend.position = "none")
}
p_up   <- make_ora_bar("05_ORA_UP.csv",   "UP in AD")
p_down <- make_ora_bar("05_ORA_DOWN.csv", "DOWN in AD")
if (!is.null(p_up))   save_plot(p_up,   "07_ORA_UP",   9, 5.5)
if (!is.null(p_down)) save_plot(p_down, "08_ORA_DOWN", 9, 5.5)

# =============================================================
# 8. GSEA top 20 bar
# =============================================================
cat("[8] GSEA top 20\n")
gsea <- read.csv(file.path(OUT_DIR, "05_GSEA_all.csv"))
gsea <- gsea %>% filter(!is.na(NES)) %>%
  arrange(desc(abs(NES))) %>% slice_head(n = 20) %>%
  mutate(label = factor(Description, levels = rev(Description)),
         direction = ifelse(NES > 0, "Up in AD", "Down in AD"))
p_gsea <- ggplot(gsea, aes(x = NES, y = label, fill = direction)) +
  geom_col() +
  scale_fill_manual(values = c("Up in AD" = "#d73027", "Down in AD" = "#4575b4")) +
  labs(title = "GSEA — top 20 pathways by |NES|",
       x = "Normalized enrichment score", y = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "top")
save_plot(p_gsea, "09_GSEA_top20", 10, 6.5)

cat("\nAll plots written to:", PLOT_DIR, "\n")
cat("Files:\n")
for (f in list.files(PLOT_DIR)) cat("  ", f, "\n")