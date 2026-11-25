# =============================================================
# Script: biolysis/05_enrichment.r
# Step 2: Pathway & Functional Enrichment
# Input : outputs/04_limma_results.csv
# Output: outputs/05_ORA_UP.csv
#         outputs/05_ORA_DOWN.csv
#         outputs/05_GSEA_all.csv
# =============================================================

# ---------- 1. Install if missing ----------
need <- c("clusterProfiler", "org.Hs.eg.db", "enrichplot", "DOSE")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install(miss, ask = FALSE, update = FALSE)
}

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(DOSE)
})

# ---------- 2. Paths ----------
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) == 1) return(dirname(normalizePath(sub("^--file=", "", f))))
  getwd()
}
SCRIPT_DIR <- get_script_dir()
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")

# ---------- 3. Load limma results ----------
tt <- read.csv(file.path(OUT_DIR, "04_limma_results.csv"), stringsAsFactors = FALSE)
cat("Loaded", nrow(tt), "genes from 04_limma_results.csv\n")

# ---------- 4. Convert SYMBOL -> ENTREZ ----------
gene_map <- suppressMessages(
  bitr(tt$gene, fromType = "SYMBOL", toType = "ENTREZID",
       OrgDb = org.Hs.eg.db)
)
cat("Symbols mapped to Entrez:", nrow(gene_map), "of", nrow(tt), "\n")

# ---------- 5. ORA: UP and DOWN separately ----------
sig <- tt[tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1, ]
up_sym   <- sig$gene[sig$logFC >  0]
down_sym <- sig$gene[sig$logFC <  0]
cat("UP genes  :", length(up_sym),   "\n")
cat("DOWN genes:", length(down_sym), "\n")

up_ent   <- gene_map$ENTREZID[gene_map$SYMBOL %in% up_sym]
down_ent <- gene_map$ENTREZID[gene_map$SYMBOL %in% down_sym]
universe <- gene_map$ENTREZID

run_ora <- function(entrez, tag) {
  if (length(entrez) < 5) {
    cat("Skipping", tag, "(fewer than 5 mapped genes)\n"); return(NULL)
  }
  do_enrich <- function(fun, ...) {
    tryCatch(fun(entrez, universe = universe, ...), error = function(e) NULL)
  }
  out <- list(
    BP = do_enrich(enrichGO, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "BP", pvalueCutoff = 0.05, readable = TRUE),
    MF = do_enrich(enrichGO, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "MF", pvalueCutoff = 0.05, readable = TRUE),
    CC = do_enrich(enrichGO, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                   ont = "CC", pvalueCutoff = 0.05, readable = TRUE),
    KEGG = do_enrich(enrichKEGG, organism = "hsa",
                     pvalueCutoff = 0.05)
  )
  df_list <- lapply(names(out), function(nm) {
    d <- out[[nm]]
    if (is.null(d) || nrow(as.data.frame(d)) == 0) return(NULL)
    d <- as.data.frame(d)
    d$category <- nm
    d
  })
  df_list <- Filter(Negate(is.null), df_list)
  if (!length(df_list)) return(NULL)
  res <- do.call(rbind, lapply(df_list, function(d) {
    keep <- intersect(c("category","ID","Description","GeneRatio","BgRatio",
                        "pvalue","p.adjust","qvalue","geneID","Count"),
                      colnames(d))
    d[, keep, drop = FALSE]
  }))
  res$direction <- tag
  res[order(res$p.adjust), ]
}

ora_up   <- run_ora(up_ent,   "UP")
ora_down <- run_ora(down_ent, "DOWN")

write.csv(ora_up,   file.path(OUT_DIR, "05_ORA_UP.csv"),   row.names = FALSE)
write.csv(ora_down, file.path(OUT_DIR, "05_ORA_DOWN.csv"), row.names = FALSE)
cat("\nORA top hits (UP):\n")
if (!is.null(ora_up))   print(head(ora_up[,  c("category","Description","p.adjust","Count")], 5)) else cat("  none\n")
cat("\nORA top hits (DOWN):\n")
if (!is.null(ora_down)) print(head(ora_down[,c("category","Description","p.adjust","Count")], 5)) else cat("  none\n")

# ---------- 6. GSEA on full ranked list ----------
rank_df <- tt[!is.na(tt$P.Value) & tt$P.Value > 0, ]
rank_df$score <- sign(rank_df$logFC) * -log10(rank_df$P.Value)
rank_df <- rank_df[order(-rank_df$score), ]
rank_df <- merge(rank_df, gene_map, by.x = "gene", by.y = "SYMBOL")
rank_df <- rank_df[!duplicated(rank_df$ENTREZID), ]
geneList <- rank_df$score
names(geneList) <- rank_df$ENTREZID
geneList <- sort(geneList, decreasing = TRUE)
cat("\nGSEA ranked list:", length(geneList), "genes\n")

gsea_res <- tryCatch(
  gseGO(geneList     = geneList,
        OrgDb        = org.Hs.eg.db,
        keyType      = "ENTREZID",
        ont          = "BP",
        minGSSize    = 15,
        maxGSSize    = 500,
        pvalueCutoff = 0.05,
        verbose      = FALSE),
  error = function(e) { cat("GSEA error:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(gsea_res) && nrow(as.data.frame(gsea_res)) > 0) {
  gsea_df <- as.data.frame(gsea_res)
  write.csv(gsea_df, file.path(OUT_DIR, "05_GSEA_all.csv"), row.names = FALSE)
  cat("GSEA significant pathways:", nrow(gsea_df), "\n")
  cat("\nGSEA top (by NES):\n")
  print(head(gsea_df[, c("ID","Description","NES","p.adjust")], 10))
} else {
  cat("No GSEA results.\n")
}

cat("\nSaved:\n")
for (f in c("05_ORA_UP.csv","05_ORA_DOWN.csv","05_GSEA_all.csv")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-24s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}