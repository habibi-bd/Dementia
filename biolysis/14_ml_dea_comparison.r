# =============================================================
# Script: biolysis/14_ml_dea_comparison.r
# Purpose: Integrate ML top-15 (RRF consensus) with DEA/WGCNA/validation
# Input : ML list (hard-coded below from user's RRF output)
#         outputs/04_limma_results.csv
#         outputs/07_wgcna_hub_genes.csv
#         outputs/12_final_validation_matrix.csv
#         outputs/12_final_ranking.csv
# Output: outputs/14_ml_vs_dea_table.csv
#         outputs/14_intersection_genes.csv
#         outputs/14_combined_consensus.csv
#         outputs/plots/14_evidence_overlap.png
#         outputs/plots/14_combined_heatmap.png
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
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---------- ML top 15 (paste from user's RRF consensus) ----------
ml <- data.frame(
  Gene          = c("PPEF1","ZFP36L1","ITPKB","GFAP","NRN1",
                    "CA10","NEUROD6","NFKBIA","NCALD","RGS4",
                    "RERG","EMP3","CINP","KCNIP3","SPRY4"),
  ML_Rank       = 1:15,
  Model_Support = c(6,5,4,4,4,4,3,3,3,3,2,2,2,2,2),
  Best_Rank     = c(2,1,1,5,4,8,2,4,6,10,1,2,3,5,8),
  RRF_Score     = c(0.093392,0.075745,0.065574,0.061538,0.060401,
                    0.058610,0.048387,0.046875,0.045455,0.042857,
                    0.032787,0.030835,0.030798,0.030536,0.028992),
  stringsAsFactors = FALSE
)

# ---------- Load existing evidence ----------
dea   <- read.csv(file.path(OUT_DIR, "04_limma_results.csv"))
hub   <- read.csv(file.path(OUT_DIR, "07_wgcna_hub_genes.csv"))
val_m <- read.csv(file.path(OUT_DIR, "12_final_validation_matrix.csv"))
rank  <- read.csv(file.path(OUT_DIR, "12_final_ranking.csv"))
top10 <- read.csv(file.path(OUT_DIR, "13_top10_candidates.csv"))

# ---------- Per-ML-gene evidence ----------
ml_ev <- ml %>%
  left_join(dea %>% select(gene, DEA_logFC = logFC,
                           DEA_p = P.Value,
                           DEA_adjp = adj.P.Val,
                           DEA_t = t),
            by = c("Gene" = "gene")) %>%
  left_join(hub %>% select(gene, kME, GS_AD),
            by = c("Gene" = "gene")) %>%
  left_join(rank %>% select(gene, n_datasets, n_same_direction,
                             n_nominal_p, n_FDR, mean_logFC,
                             tier),
            by = c("Gene" = "gene"))

ml_ev$in_DEA      <- !is.na(ml_ev$DEA_p)
ml_ev$DEA_sig     <- ml_ev$in_DEA & ml_ev$DEA_adjp < 0.05
ml_ev$DEA_strong  <- ml_ev$in_DEA & ml_ev$DEA_adjp < 0.05 &
                     abs(ml_ev$DEA_logFC) > 1
ml_ev$in_WGCNA    <- !is.na(ml_ev$kME)
ml_ev$in_top10    <- ml_ev$Gene %in% top10$gene

# Count how many of the "ML list" are in the DEA-WGCNA top evidence
n_in_top15 <- sum(ml_ev$in_WGCNA)
n_in_top10 <- sum(ml_ev$in_top10)
cat("ML top 15 overlap:\n")
cat("  In DEA (any):           ", sum(ml_ev$in_DEA), "/15\n")
cat("  DEA significant:        ", sum(ml_ev$DEA_sig), "/15\n")
cat("  DEA strong (|logFC|>1): ", sum(ml_ev$DEA_strong), "/15\n")
cat("  In WGCNA hub set:       ", sum(ml_ev$in_WGCNA), "/15\n")
cat("  In our top-10 final:    ", sum(ml_ev$in_top10), "/15\n\n")

# ---------- Combined consensus for ML list ----------
ml_ev$evidence_score <- 0
ml_ev$evidence_score <- ml_ev$evidence_score + 1*ml_ev$in_DEA
ml_ev$evidence_score <- ml_ev$evidence_score + 1*ml_ev$DEA_sig
ml_ev$evidence_score <- ml_ev$evidence_score + 1*ml_ev$DEA_strong
ml_ev$evidence_score <- ml_ev$evidence_score + 1*ml_ev$in_WGCNA
ml_ev$evidence_score <- ml_ev$evidence_score + 1*ml_ev$in_top10

ml_ev <- ml_ev[order(-ml_ev$evidence_score, ml_ev$ML_Rank), ]
write.csv(ml_ev, file.path(OUT_DIR, "14_ml_vs_dea_table.csv"), row.names = FALSE)

cat("ML genes ranked by combined evidence:\n")
print(ml_ev[, c("Gene","ML_Rank","DEA_adjp","DEA_logFC",
                "kME","n_nominal_p","n_FDR","evidence_score")])

# ---------- Intersection: genes in BOTH ML list and top-10 ----------
inter <- intersect(ml$Gene, top10$gene)
cat("\nIntersection ML top15 ∩ DEA-WGCNA top10:",
    length(inter), "genes\n")
if (length(inter)) {
  cat("  Genes:", paste(inter, collapse=", "), "\n")
  write.csv(data.frame(gene = inter),
            file.path(OUT_DIR, "14_intersection_genes.csv"),
            row.names = FALSE)
} else {
  # Also check overlap with top-15 (broader)
  inter15 <- intersect(ml$Gene, read.csv(
    file.path(OUT_DIR, "09_top15_candidates.csv"))$gene)
  cat("Intersection with top-15 (broader):", length(inter15), "genes\n")
  if (length(inter15)) cat("  Genes:", paste(inter15, collapse=", "), "\n")
  write.csv(data.frame(gene = inter15),
            file.path(OUT_DIR, "14_intersection_genes.csv"),
            row.names = FALSE)
}

# ---------- Combined consensus table (all genes from both pipelines) ----------
all_genes <- union(ml$Gene, top10$gene)
comb <- data.frame(gene = all_genes, stringsAsFactors = FALSE)
comb <- comb %>%
  left_join(ml %>% select(gene = Gene, ML_Rank, Model_Support,
                           RRF_Score),
            by = "gene") %>%
  left_join(dea %>% select(gene, DEA_logFC = logFC,
                           DEA_adjp = adj.P.Val),
            by = "gene") %>%
  left_join(hub %>% select(gene, kME, GS_AD),
            by = "gene") %>%
  left_join(rank %>% select(gene, n_datasets, n_same_direction,
                             n_nominal_p, n_FDR,
                             validation_tier = tier),
            by = "gene")

comb$pipeline <- ifelse(!is.na(comb$ML_Rank) & comb$gene %in% top10$gene,
                        "Both",
                 ifelse(!is.na(comb$ML_Rank), "ML only",
                 "DEA-WGCNA only"))
comb$in_DEA_sig   <- !is.na(comb$DEA_adjp) & comb$DEA_adjp < 0.05
comb$in_WGCNA     <- !is.na(comb$kME)
comb$FDR_repl     <- !is.na(comb$n_FDR) & comb$n_FDR >= 2

comb$final_score <- 0
comb$final_score <- comb$final_score + 1*comb$in_DEA_sig
comb$final_score <- comb$final_score + 1*comb$in_WGCNA
comb$final_score <- comb$final_score + 1*comb$FDR_repl
comb$final_score <- comb$final_score +
                    as.numeric(comb$pipeline == "Both")

comb <- comb[order(-comb$final_score,
                   ifelse(is.na(comb$ML_Rank), 999, comb$ML_Rank)), ]
write.csv(comb, file.path(OUT_DIR, "14_combined_consensus.csv"),
          row.names = FALSE)

cat("\n=== COMBINED CONSENSUS (both pipelines) ===\n")
print(comb[, c("gene","pipeline","ML_Rank","DEA_adjp","kME",
               "n_FDR","final_score")])

# ---------- Evidence overlap plot ----------
# Simple 2-bar summary: how many ML genes are in each DEA evidence category
counts <- data.frame(
  category = c("ML top 15",
               "  in DEA (any)",
               "  DEA significant",
               "  DEA strong (|logFC|>1)",
               "  WGCNA hub",
               "  In DEA-WGCNA top 10"),
  n = c(nrow(ml), sum(ml_ev$in_DEA), sum(ml_ev$DEA_sig),
        sum(ml_ev$DEA_strong), sum(ml_ev$in_WGCNA),
        sum(ml_ev$in_top10))
)
counts$category <- factor(counts$category, levels = rev(counts$category))
p_overlap <- ggplot(counts, aes(category, n, fill = n > 0)) +
  geom_col() +
  geom_text(aes(label = n), hjust = -0.3, size = 4) +
  scale_fill_manual(values = c("TRUE" = "#d73027", "FALSE" = "grey75"),
                    guide = "none") +
  coord_flip() +
  labs(title = "Overlap of ML top-15 with DEA / WGCNA evidence",
       x = NULL, y = "Count (max 15)") +
  theme_bw(base_size = 11)
png(file.path(PLOT_DIR, "14_evidence_overlap.png"),
    width = 8*150, height = 5*150, res = 150)
print(p_overlap); dev.off()
cat("\n  saved: 14_evidence_overlap\n")

# ---------- Combined evidence heatmap ----------
hm_genes <- comb$gene[1:min(20, nrow(comb))]
hm_df <- comb %>%
  filter(gene %in% hm_genes) %>%
  select(gene, pipeline, in_DEA_sig, in_WGCNA, FDR_repl) %>%
  pivot_longer(c(in_DEA_sig, in_WGCNA, FDR_repl),
               names_to = "evidence", values_to = "present") %>%
  mutate(evidence = factor(evidence,
                           levels = c("FDR_repl","in_WGCNA","in_DEA_sig"),
                           labels = c("Validated FDR",
                                      "WGCNA hub",
                                      "DEA sig")))
hm_df$gene <- factor(hm_df$gene, levels = rev(hm_genes))
p_hm <- ggplot(hm_df, aes(evidence, gene, fill = present)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("TRUE" = "#1a9850", "FALSE" = "grey90"),
                    guide = "none") +
  labs(title = "Combined evidence per gene",
       subtitle = "ML-only, DEA-WGCNA-only, or Both",
       x = NULL, y = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
png(file.path(PLOT_DIR, "14_combined_heatmap.png"),
    width = 7*150, height = 8*150, res = 150)
print(p_hm); dev.off()
cat("  saved: 14_combined_heatmap\n")

# ---------- Final counts ----------
cat("\n=== FINAL SUMMARY ===\n")
cat("ML top 15 genes analyzed\n")
cat("  Also DEA-significant in GSE5281:", sum(ml_ev$DEA_sig), "\n")
cat("  Also WGCNA hub genes          :", sum(ml_ev$in_WGCNA), "\n")
cat("  In our final top-10           :", sum(ml_ev$in_top10), "\n")
cat("  Validated FDR in >=2 cohorts  :",
    sum(!is.na(ml_ev$n_FDR) & ml_ev$n_FDR >= 2), "\n")

cat("\nSaved:\n")
for (f in c("14_ml_vs_dea_table.csv",
            "14_intersection_genes.csv",
            "14_combined_consensus.csv",
            "plots/14_evidence_overlap.png",
            "plots/14_combined_heatmap.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-38s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}