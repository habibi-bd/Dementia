# =============================================================
# Script: biolysisv2/step6c_functional_categories.r
# Purpose: Instead of enrichment (which failed due to diversity),
#          categorize the 115 candidates into biological functions
# Output: outputs/step6_functional_categories.csv
#         outputs/plots/step6_functional_categories.png
# =============================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr)
})

OUT_DIR  <- "d:/Alzheimer/biolysisv2/outputs"
PLOT_DIR <- file.path(OUT_DIR, "plots")

cand <- read.csv(file.path(OUT_DIR, "step2_candidate_genes.csv"))
cat("Candidates:", nrow(cand), "\n")

# Manual functional categorization based on known biology
functional_map <- list(
  "Transcription / chromatin" = c(
    "ZAK","SOX9","BBX","ZNF160","ZNF721","CDK13","POU3F2",
    "NFIC","EP400","EPC1","RBBP4","SMC3","NKX2-2"
  ),
  "RNA splicing / processing" = c(
    "SRRM2","DDX59","RBM25","SCAF11","SCAF4","FXR1",
    "ZC3H7B","SYMPK","TSR1","NUCKS1"
  ),
  "Proteostasis / ubiquitin" = c(
    "FAM63A","KLHL21","MID1","OPTN","PDCD6","CMBL"
  ),
  "Mitochondrial / metabolism" = c(
    "CKMT1A","SLC25A33","ATP5C1","ATP5B","ACACB","P4HTM"
  ),
  "Cytoskeleton / trafficking" = c(
    "RHOQ","TNPO1","LPP","LRRFIP1","AKAP13","MZT2B"
  ),
  "Apoptosis / cell death" = c(
    "CASP6","SAV1","ZAK"
  ),
  "RNA modification" = c(
    "NSUN6"
  ),
  "Membrane / vascular" = c(
    "ATP8B1","PGF","PLGLB1","SLC35E1","ADAM33"
  ),
  "Other / uncharacterized" = c()  # will be filled automatically
)

# Assign each candidate to a category
cand$category <- "Other / uncharacterized"
for (cat_name in names(functional_map)) {
  if (cat_name == "Other / uncharacterized") next
  cand$category[cand$gene %in% functional_map[[cat_name]]] <- cat_name
}

# Count per category
cat_counts <- cand %>%
  group_by(category) %>%
  summarise(n = n(), genes = paste(gene, collapse = ", ")) %>%
  arrange(desc(n))

write.csv(cat_counts[, c("category","n","genes")],
          file.path(OUT_DIR, "step6_functional_categories.csv"),
          row.names = FALSE)

cat("\n=== FUNCTIONAL CATEGORIES ===\n")
print(cat_counts[, c("category","n")])

# Highlight which categories contain top-10 genes
top10 <- read.csv(file.path(OUT_DIR, "step3_top10.csv"))
cand$is_top10 <- cand$gene %in% top10$gene
top10_cat <- cand %>%
  filter(is_top10) %>%
  group_by(category) %>%
  summarise(n_top10 = n(), top10_genes = paste(gene, collapse = ", "))

cat("\n=== TOP 10 GENES BY CATEGORY ===\n")
print(top10_cat)

# Plot
cat_counts$category <- factor(cat_counts$category,
                              levels = rev(cat_counts$category))
p <- ggplot(cat_counts, aes(n, category, fill = category)) +
  geom_col() +
  geom_text(aes(label = n), hjust = -0.3, size = 3.5) +
  scale_fill_brewer(palette = "Set3", guide = "none") +
  labs(title = "Functional categories of 115 DEA-WGCNA candidates",
       subtitle = "Diverse functions — no single pathway dominates",
       x = "Number of genes", y = NULL) +
  theme_bw(base_size = 11)

ggsave(file.path(PLOT_DIR, "step6_functional_categories.png"),
       p, width = 9, height = 5, dpi = 150, bg = "white")
cat("\n  saved: step6_functional_categories.png\n")

cat("\n=== SUMMARY ===\n")
cat("  Total candidates:", nrow(cand), "\n")
cat("  Categories represented:", nrow(cat_counts), "\n")
cat("  Largest category:", cat_counts$category[1],
    "(", cat_counts$n[1], "genes)\n")
cat("  Top 10 genes span", nrow(top10_cat), "categories\n")