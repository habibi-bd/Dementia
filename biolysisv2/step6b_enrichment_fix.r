# =============================================================
# Script: biolysisv2/step6b_enrichment_fix.r
# Purpose: Produce the two missing enrichment outputs
# =============================================================

suppressPackageStartupMessages({
  library(clusterProfiler); library(org.Hs.eg.db)
  library(ggplot2); library(dplyr)
})

OUT_DIR  <- "d:/Alzheimer/biolysisv2/outputs"
PLOT_DIR <- file.path(OUT_DIR, "plots")

cand <- read.csv(file.path(OUT_DIR, "step2_candidate_genes.csv"))
cat("Candidates:", nrow(cand), "\n")

gene_map <- suppressMessages(
  bitr(cand$gene, fromType = "SYMBOL", toType = "ENTREZID",
       OrgDb = org.Hs.eg.db)
)
cat("Mapped to Entrez:", nrow(gene_map), "\n")
entrez <- gene_map$ENTREZID

# Query GO-BP and KEGG with nominal p < 0.2
bp <- enrichGO(entrez, OrgDb = org.Hs.eg.db, ont = "BP",
               pvalueCutoff = 0.2, readable = TRUE)
kg <- enrichKEGG(entrez, organism = "hsa", pvalueCutoff = 0.2)

res <- list()
if (!is.null(bp) && nrow(as.data.frame(bp)) > 0) {
  d <- as.data.frame(bp); d$category <- "GO_BP"; res[["BP"]] <- d
}
if (!is.null(kg) && nrow(as.data.frame(kg)) > 0) {
  d <- as.data.frame(kg); d$category <- "KEGG"; res[["KEGG"]] <- d
}

if (length(res) > 0) {
  df <- do.call(rbind, res)
  df <- df[order(df$pvalue), ]
  write.csv(df, file.path(OUT_DIR, "step6_enrichment_115.csv"),
            row.names = FALSE)
  cat("Enriched terms (nominal p<0.2):", nrow(df), "\n")
  cat("\nTop 10 terms:\n")
  print(head(df[, c("category","Description","pvalue","Count")], 10))

  # Bar plot
  top <- head(df, 15)
  top$Term <- paste0(top$category, ": ", substr(top$Description, 1, 50))
  top$Term <- factor(top$Term, levels = rev(top$Term))
  top$score <- -log10(top$pvalue)
  p <- ggplot(top, aes(score, Term, fill = category)) +
    geom_col() +
    labs(title = "Enrichment of 115 DEA-WGCNA candidates (nominal p<0.2)",
         x = "-log10(P)", y = NULL) +
    theme_bw(10) + theme(legend.position = "top")
  ggsave(file.path(PLOT_DIR, "step6_enrichment_bar.png"),
         p, width = 10, height = 6, dpi = 150, bg = "white")
  cat("Saved: step6_enrichment_bar.png\n")
} else {
  cat("No enrichment terms found even at nominal p<0.2.\n")
  cat("The 115 candidates span too many diverse functions.\n")
}

# Summary of what exists
cat("\n=== Final outputs ===\n")
for (f in c("step6_enrichment_115.csv",
            "step6_final_evidence_table.csv",
            "plots/step6_enrichment_bar.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-42s exists=%s size=%.1f KB\n",
              f, file.exists(p),
              ifelse(file.exists(p), file.info(p)$size/1024, 0)))
}