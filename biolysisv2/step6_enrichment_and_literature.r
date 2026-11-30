# =============================================================
# Script: biolysisv2/step6_enrichment_and_literature.r
# Purpose: STEP 6 — Enrichment + literature + final evidence table
# =============================================================

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db)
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

cat("=== STEP 6: ENRICHMENT + LITERATURE ===\n\n")

# =============================================================
# 1. Load data
# =============================================================
cand   <- read.csv(file.path(OUT_DIR, "step2_candidate_genes.csv"))
top10  <- read.csv(file.path(OUT_DIR, "step3_top10.csv"))
cell   <- read.csv(file.path(OUT_DIR, "step4_celltype_correlation.csv"),
                   row.names = 1)
ppi    <- read.csv(file.path(OUT_DIR, "step5_ppi_hub_scores.csv"))
cand_genes  <- cand$gene
top10_genes <- top10$gene
cat("Candidates:", length(cand_genes), " | Top 10:", length(top10_genes), "\n")

# =============================================================
# 2. Enrichment of 115 candidates
# =============================================================
cat("\n[1] Running enrichment on 115 candidates...\n")
gene_map <- suppressMessages(
  bitr(cand_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
)
cat("  Mapped to Entrez:", nrow(gene_map), "/", length(cand_genes), "\n")
entrez <- gene_map$ENTREZID

enrich_bp   <- enrichGO(entrez, OrgDb = org.Hs.eg.db, ont = "BP",
                        pvalueCutoff = 0.05, readable = TRUE)
enrich_kegg <- enrichKEGG(entrez, organism = "hsa", pvalueCutoff = 0.05)

enrich_combined <- list()
if (!is.null(enrich_bp) && nrow(as.data.frame(enrich_bp)) > 0) {
  d <- as.data.frame(enrich_bp); d$category <- "GO_BP"
  enrich_combined[["BP"]] <- d[, c("category","ID","Description",
                                   "GeneRatio","pvalue","p.adjust","Count")]
}
if (!is.null(enrich_kegg) && nrow(as.data.frame(enrich_kegg)) > 0) {
  d <- as.data.frame(enrich_kegg); d$category <- "KEGG"
  enrich_combined[["KEGG"]] <- d[, c("category","ID","Description",
                                     "GeneRatio","pvalue","p.adjust","Count")]
}

if (length(enrich_combined) > 0) {
  enrich_df <- do.call(rbind, enrich_combined)
  enrich_df <- enrich_df[order(enrich_df$p.adjust), ]
  write.csv(enrich_df, file.path(OUT_DIR, "step6_enrichment_115.csv"),
            row.names = FALSE)
  cat("  Enriched terms (adj.P<0.05):", nrow(enrich_df), "\n")
  top_terms <- head(enrich_df, 15)
} else {
  cat("  No significant enrichment at adj.P<0.05.\n")
  cat("  Using nominal p-values for display...\n")
  # Re-run with relaxed threshold to get something to plot
  enrich_bp   <- enrichGO(entrez, OrgDb = org.Hs.eg.db, ont = "BP",
                          pvalueCutoff = 0.2, readable = TRUE)
  enrich_kegg <- enrichKEGG(entrez, organism = "hsa", pvalueCutoff = 0.2)
  enrich_combined <- list()
  if (!is.null(enrich_bp) && nrow(as.data.frame(enrich_bp)) > 0) {
    d <- as.data.frame(enrich_bp); d$category <- "GO_BP"
    enrich_combined[["BP"]] <- d[, c("category","ID","Description",
                                     "GeneRatio","pvalue","p.adjust","Count")]
  }
  if (!is.null(enrich_kegg) && nrow(as.data.frame(enrich_kegg)) > 0) {
    d <- as.data.frame(enrich_kegg); d$category <- "KEGG"
    enrich_combined[["KEGG"]] <- d[, c("category","ID","Description",
                                       "GeneRatio","pvalue","p.adjust","Count")]
  }
  if (length(enrich_combined) > 0) {
    enrich_df <- do.call(rbind, enrich_combined)
    enrich_df <- enrich_df[order(enrich_df$pvalue), ]
    write.csv(enrich_df, file.path(OUT_DIR, "step6_enrichment_115.csv"),
              row.names = FALSE)
    top_terms <- head(enrich_df, 15)
    cat("  Terms at nominal p<0.2:", nrow(enrich_df), "\n")
  } else {
    top_terms <- NULL
  }
}

if (!is.null(top_terms) && nrow(top_terms) > 0) {
  top_terms$Term <- paste0(top_terms$category, ": ",
                           substr(top_terms$Description, 1, 50))
  top_terms$Term <- factor(top_terms$Term, levels = rev(top_terms$Term))
  score_col <- if ("p.adjust" %in% colnames(top_terms)) "p.adjust" else "pvalue"
  top_terms$score <- -log10(top_terms[[score_col]])
  p <- ggplot(top_terms, aes(score, Term, fill = category)) +
    geom_col() +
    labs(title = "Enrichment of 115 DEA-WGCNA candidates",
         subtitle = if (score_col == "p.adjust") "adj.P < 0.05" else "nominal P < 0.2",
         x = "-log10(P)", y = NULL) +
    theme_bw(base_size = 10) +
    theme(legend.position = "top")
  ggsave(file.path(PLOT_DIR, "step6_enrichment_bar.png"),
         p, width = 10, height = 6, dpi = 150, bg = "white")
  cat("  saved: step6_enrichment_bar.png\n")
  cat("\n  Top 10 enriched terms:\n")
  print(head(top_terms[, c("category","Description",score_col,"Count")], 10))
}

# =============================================================
# 3. Final evidence table for top 10
# =============================================================
cat("\n[2] Building final evidence table for top 10...\n")

# Cell-type classification — from the cell correlation matrix directly
cell_sub <- cell[rownames(cell) %in% top10_genes, , drop = FALSE]
cell_max <- apply(abs(cell_sub), 1, max, na.rm = TRUE)
cell_class <- ifelse(cell_max > 0.7, "cell-type proxy",
              ifelse(cell_max < 0.4, "cell-state gene",
                     "intermediate"))
cell_df <- data.frame(gene = rownames(cell_sub),
                      celltype_max_r = cell_max,
                      celltype_class = cell_class,
                      stringsAsFactors = FALSE)

# PPI status
ppi_sub <- ppi[ppi$original %in% top10_genes | ppi$gene %in% top10_genes, ]
ppi_df <- data.frame(
  gene = ifelse(ppi_sub$original %in% top10_genes,
                ppi_sub$original, ppi_sub$gene),
  ppi_degree = ppi_sub$degree,
  ppi_betweenness = ppi_sub$betweenness,
  stringsAsFactors = FALSE
)
# For genes not in PPI, mark as isolated
missing_ppi <- setdiff(top10_genes, ppi_df$gene)
if (length(missing_ppi) > 0) {
  ppi_df <- rbind(ppi_df,
                  data.frame(gene = missing_ppi,
                             ppi_degree = 0,
                             ppi_betweenness = 0))
}
ppi_df$ppi_status <- ifelse(ppi_df$ppi_degree >= 2, "hub",
                     ifelse(ppi_df$ppi_degree == 1, "connected",
                            "isolated"))

# Known AD genes
known_ad_genes <- c(
  "APOE","BIN1","CLU","PICALM","CR1","MS4A6A","MS4A4E","CD33","ABCA7",
  "SORL1","PTK2B","SLC24A4","ZCWPW1","CELF1","FERMT2","CASS4","INPP5D",
  "MEF2C","HLA-DRB5","TREM2","PLCG2","ABI3","ADAM10","ACE","ADAMTS1",
  "ECHDC3","WDR12","SPI1","JAZF1","HS3ST1","SCIMP","RASGEF1C","IQCK",
  "APP","PSEN1","PSEN2","MAPT","GRN","TARDBP","FUS","OPTN","SQSTM1",
  "CASP6","SRRM2","GFAP","SNAP25","SYT1","NEFL","NEFM","SST","VIP","CRH"
)

top10_detail <- top10 %>%
  left_join(cell_df, by = "gene") %>%
  left_join(ppi_df[, c("gene","ppi_degree","ppi_betweenness","ppi_status")],
            by = "gene") %>%
  mutate(
    known_ad = gene %in% known_ad_genes,
    causal_score = 
      as.numeric(n_FDR >= 2) +
      as.numeric(celltype_class == "cell-state gene") +
      as.numeric(ppi_status == "hub") +
      as.numeric(known_ad) +
      as.numeric(n_nominal_p >= 3)
  ) %>%
  arrange(desc(causal_score), desc(n_FDR))

write.csv(top10_detail,
          file.path(OUT_DIR, "step6_final_evidence_table.csv"),
          row.names = FALSE)

cat("\n  === FINAL EVIDENCE TABLE ===\n")
print(top10_detail[, c("gene","n_FDR","celltype_max_r","celltype_class",
                        "ppi_status","known_ad","causal_score")])

cat("\n  === GENES WITH KNOWN AD LITERATURE ===\n")
print(top10_detail$gene[top10_detail$known_ad])

cat("\n  === TOP 5 STRONGEST CAUSAL CANDIDATES ===\n")
print(head(top10_detail[, c("gene","causal_score","celltype_class",
                             "ppi_status","known_ad")], 5))

# =============================================================
# 4. Summary
# =============================================================
cat("\n=== STEP 6 COMPLETE ===\n")
cat("  Saved:\n")
for (f in c("step6_enrichment_115.csv",
            "step6_final_evidence_table.csv",
            "plots/step6_enrichment_bar.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("    %-42s exists=%s size=%.1f KB\n",
              f, file.exists(p),
              ifelse(file.exists(p), file.info(p)$size/1024, 0)))
}