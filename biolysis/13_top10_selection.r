# =============================================================
# Script: biolysis/13_top10_selection.r
# Purpose: Formal top-10 selection with relaxed criteria
# Input : outputs/12_final_ranking.csv, outputs/12_final_validation_matrix.csv
#         outputs/09_top15_candidates.csv, outputs/07_wgcna_hub_genes.csv
# Output: outputs/13_top10_candidates.csv
#         outputs/plots/13_top10_summary.png
# =============================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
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

rank     <- read.csv(file.path(OUT_DIR, "12_final_ranking.csv"))
val_mat  <- read.csv(file.path(OUT_DIR, "12_final_validation_matrix.csv"))
top15    <- read.csv(file.path(OUT_DIR, "09_top15_candidates.csv"))
hub      <- read.csv(file.path(OUT_DIR, "07_wgcna_hub_genes.csv"))

# ---- Relaxed top-10 selection ----
top10 <- rank %>%
  mutate(
    direction_strong   = n_same_direction / n_datasets >= 0.66,
    has_fdr_or_multi_p = n_FDR >= 1 | n_nominal_p >= 2,
    is_hub             = gene %in% hub$gene
  ) %>%
  filter(direction_strong & has_fdr_or_multi_p & is_hub) %>%
  arrange(desc(n_FDR), desc(n_nominal_p), desc(n_same_direction),
          desc(mean_logFC)) %>%
  head(10) %>%
  left_join(top15[, c("gene","kME","GS_AD","logFC_5281","adj.P.Val_5281","score")],
            by = "gene")

# Add biological annotation column
top10$category <- c(
  FAM63A    = "Proteostasis",
  SRRM2     = "Splicing",
  NSUN6     = "RNA modification",
  CASP6     = "Apoptosis",
  PLGLB1    = "Plasminogen system",
  TNPO1     = "Nuclear transport",
  ZNF160    = "Transcription",
  SLC35E1   = "Membrane transport",
  LOC729966 = "Uncharacterized",
  ATP8B1    = "Phospholipid flippase"
)[top10$gene]

cat("FINAL TOP 10 CANDIDATES\n")
cat("=======================\n")
print(top10[, c("gene","category","n_datasets","n_same_direction",
                "n_nominal_p","n_FDR","kME","GS_AD","logFC_5281")])

write.csv(top10, file.path(OUT_DIR, "13_top10_candidates.csv"),
          row.names = FALSE)

# ---- Evidence heatmap ----
hm_df <- top10 %>%
  select(gene, n_same_direction, n_nominal_p, n_FDR) %>%
  pivot_longer(-gene, names_to = "metric", values_to = "value")
hm_df$gene   <- factor(hm_df$gene, levels = rev(top10$gene))
hm_df$metric <- factor(hm_df$metric,
                       levels = c("n_FDR","n_nominal_p","n_same_direction"),
                       labels = c("FDR<0.05","Nominal p<0.05",
                                  "Same direction"))
p_hm <- ggplot(hm_df, aes(metric, gene, fill = value)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = value), size = 4, fontface = "bold") +
  scale_fill_gradient(low = "white", high = "#d73027") +
  labs(title = "Top 10 final candidates — validation evidence",
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

png(file.path(PLOT_DIR, "13_top10_summary.png"),
    width = 7*150, height = 6*150, res = 150)
print(p_hm); dev.off()
cat("  saved: 13_top10_summary\n")

# ---- LogFC bar across all cohorts ----
lf <- val_mat %>% filter(gene %in% top10$gene)
lf$gene <- factor(lf$gene, levels = rev(top10$gene))
p_bar <- ggplot(lf, aes(x = logFC, y = gene, fill = same_direction)) +
  geom_boxplot(outlier.size = 0.5) +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
  scale_fill_manual(values = c("TRUE" = "#1a9850", "FALSE" = "#d73027")) +
  labs(title = "logFC across 6 validation cohorts",
       x = "logFC (AD vs Control)", y = NULL,
       fill = "Direction OK") +
  theme_bw(base_size = 11)

png(file.path(PLOT_DIR, "13_top10_logFC.png"),
    width = 7*150, height = 5*150, res = 150)
print(p_bar); dev.off()
cat("  saved: 13_top10_logFC\n")

cat("\nSaved:\n")
for (f in c("13_top10_candidates.csv",
            "plots/13_top10_summary.png",
            "plots/13_top10_logFC.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-38s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}