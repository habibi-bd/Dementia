# =============================================================
# Script: biolysis/09_final_candidates.r
# Purpose: Consensus ranking (no ggsave anywhere)
# =============================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr)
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

# ---------- Load ----------
dea  <- read.csv(file.path(OUT_DIR, "04_limma_results.csv"))
hub  <- read.csv(file.path(OUT_DIR, "07_wgcna_hub_genes.csv"))
repl <- read.csv(file.path(OUT_DIR, "08_replicated_hubs.csv"))

cat("DEA genes:", nrow(dea), " Hub genes:", nrow(hub),
    " Replication table:", nrow(repl), "\n\n")

# ---------- Consensus ----------
cons <- repl %>%
  select(gene, module, kME, GS_AD,
         logFC_1297 = logFC,
         P.Value_1297 = P.Value,
         adj.P.Val_1297 = adj.P.Val,
         same_direction, repl_tier) %>%
  left_join(dea %>% select(gene,
                           logFC_5281     = logFC,
                           adj.P.Val_5281 = adj.P.Val,
                           t_5281         = t),
            by = "gene")

cons$score <- 0
cons$score <- cons$score + 1 * (cons$adj.P.Val_5281 < 0.05)
cons$score <- cons$score + 1 * (cons$repl_tier != "none")
cons$score <- cons$score + 1 * (cons$repl_tier %in% c("nominal_p","FDR"))
cons$score <- cons$score + 1 * (cons$kME > 0.7)
cons$score <- cons$score + 1 * (abs(cons$GS_AD) > 0.5)

cons  <- cons[order(-cons$score, -cons$kME), ]
top15 <- head(cons, 15)

cat("Top 15 candidates:\n")
print(top15[, c("gene","module","kME","GS_AD",
                "logFC_5281","adj.P.Val_5281",
                "logFC_1297","P.Value_1297",
                "repl_tier","score")])

write.csv(cons,  file.path(OUT_DIR, "09_final_candidates.csv"), row.names = FALSE)
write.csv(top15, file.path(OUT_DIR, "09_top15_candidates.csv"), row.names = FALSE)

# ---------- Plot 1: score distribution (png device, not ggsave) ----------
cons$score_f <- factor(cons$score, levels = 0:5)
score_tab <- as.data.frame(table(cons$score_f))
colnames(score_tab) <- c("score", "count")

p_score <- ggplot(score_tab, aes(x = score, y = count)) +
  geom_col(fill = "#d73027") +
  geom_text(aes(label = count), vjust = -0.4, size = 3.5) +
  labs(title = "Consensus evidence score distribution",
       x = "Score (0-5)", y = "Number of hub genes") +
  theme_bw(base_size = 11)

png(file.path(PLOT_DIR, "09_score_distribution.png"),
    width = 7*150, height = 5*150, res = 150)
print(p_score)
dev.off()
cat("  saved: 09_score_distribution\n")

# ---------- Plot 2: top 15 bar (png device) ----------
top15$gene <- factor(top15$gene, levels = rev(top15$gene))
p_top <- ggplot(top15, aes(x = gene, y = kME, fill = factor(score))) +
  geom_col() +
  geom_text(aes(label = round(GS_AD, 2)), hjust = -0.15, size = 3) +
  coord_flip(ylim = c(0, 1.1)) +
  scale_fill_manual(values = c("4" = "#fc8d59", "5" = "#d73027")) +
  labs(title = "Top 15 final candidates (consensus score)",
       x = NULL, y = "kME (hub connectivity)", fill = "Score") +
  theme_bw(base_size = 11)

png(file.path(PLOT_DIR, "09_top15_bar.png"),
    width = 8*150, height = 6*150, res = 150)
print(p_top)
dev.off()
cat("  saved: 09_top15_bar\n")

# ---------- Report ----------
cat("\nSaved files:\n")
for (f in c("09_final_candidates.csv",
            "09_top15_candidates.csv",
            "plots/09_score_distribution.png",
            "plots/09_top15_bar.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-36s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}
cat("\nScore >= 4:", sum(cons$score >= 4),
    "  Score == 5:", sum(cons$score == 5), "\n")