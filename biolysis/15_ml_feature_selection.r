# =============================================================
# Script: biolysis/15_ml_feature_selection.r
# Purpose: ML feature selection on GSE5281 → consensus top 10
#          then merge with existing DEA-WGCNA top 10
# Input : outputs/03_gse5281_clean.rds
#         outputs/04_limma_results.csv
#         outputs/07_wgcna_hub_genes.csv
#         outputs/13_top10_candidates.csv
# Output: outputs/15_ml_top10.csv
#         outputs/15_merged_candidates.csv
#         outputs/plots/15_ml_comparison.png
# =============================================================

# ---------- Install ML packages if missing ----------
need <- c("randomForest", "e1071", "glmnet", "xgboost",
          "gbm", "ranger", "caret", "pROC", "RankAggreg")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")

suppressPackageStartupMessages({
  library(randomForest); library(e1071); library(glmnet)
  library(xgboost);      library(gbm);  library(ranger)
  library(caret);        library(pROC); library(RankAggreg)
  library(dplyr);        library(tidyr); library(ggplot2)
})

# ---------- Paths ----------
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

# ---------- Load data ----------
obj   <- readRDS(file.path(OUT_DIR, "03_gse5281_clean.rds"))
pheno <- obj$pheno
expr  <- log2(obj$expr + 1)

# Map probes to genes (reuse GPL570)
library(data.table); library(GEOquery)
GPL_DIR <- file.path(SCRIPT_DIR, "..", "data", "gpl")
read_gpl <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  lines <- readLines(con, warn = FALSE)
  if (any(grepl("!platform_table_begin", lines))) {
    s <- grep("!platform_table_begin", lines)+1
    e <- grep("!platform_table_end",   lines)-1
    lines <- lines[s:e]
  } else {
    s <- grep("^ID\t", lines)[1]; if (!is.na(s)) lines <- lines[s:length(lines)]
  }
  fread(text = lines, sep = "\t", header = TRUE,
        data.table = FALSE, quote = "", showProgress = FALSE)
}
gpl <- read_gpl(file.path(GPL_DIR, "GPL570.soft"))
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
expr_g  <- as.matrix(expr_df[, colnames(expr)])
rownames(expr_g) <- expr_df$symbol
cat("Gene matrix:", nrow(expr_g), "genes x", ncol(expr_g), "samples\n")

# Sample alignment
pheno <- pheno[colnames(expr_g), ]
y <- as.integer(pheno$disease_state == "AD")
X <- t(expr_g)
cat("Class balance: AD =", sum(y == 1), " Control =", sum(y == 0), "\n")

# ---------- Preprocess: keep only variable genes ----------
vars <- apply(X, 2, var)
keep_genes <- names(sort(vars, decreasing = TRUE))[1:5000]
X <- X[, keep_genes]
cat("Using top", ncol(X), "variable genes\n\n")

# ---------- Train/test split ----------
set.seed(42)
train_idx <- createDataPartition(y, p = 0.7, list = FALSE)
X_train <- X[train_idx, ]; y_train <- y[train_idx]
X_test  <- X[-train_idx, ]; y_test  <- y[-train_idx]

# ---------- Helper: extract top features ----------
top_features <- function(importance, name, n = 30) {
  if (is.null(names(importance))) return(NULL)
  df <- data.frame(gene = names(importance),
                   imp  = as.numeric(importance),
                   model = name,
                   stringsAsFactors = FALSE)
  df[order(-df$imp), ][1:min(n, nrow(df)), ]
}

all_feats <- list()

# ---------- 1. Random Forest ----------
cat("[1] Random Forest...\n")
set.seed(42)
rf <- randomForest(x = X_train, y = as.factor(y_train),
                   ntree = 500, importance = TRUE)
imp_rf <- importance(rf)[, "MeanDecreaseGini"]
all_feats[[1]] <- top_features(imp_rf, "RF")
cat("  trained, top gene:", all_feats[[1]]$gene[1], "\n")

# ---------- 2. SVM (linear) ----------
cat("[2] SVM (linear)...\n")
set.seed(42)
svm_fit <- svm(x = X_train, y = as.factor(y_train), kernel = "linear",
               scale = TRUE, probability = TRUE)
# SVM weights = sum(alpha_i * y_i * x_i), use coefs * SV matrix
w <- t(svm_fit$coefs) %*% svm_fit$SV
imp_svm <- abs(as.numeric(w)); names(imp_svm) <- colnames(X_train)
all_feats[[2]] <- top_features(imp_svm, "SVM")
cat("  trained, top gene:", all_feats[[2]]$gene[1], "\n")

# ---------- 3. LASSO ----------
cat("[3] LASSO...\n")
set.seed(42)
cv_lasso <- cv.glmnet(X_train, y_train, family = "binomial", alpha = 1)
lasso_coef <- coef(cv_lasso, s = "lambda.min")[-1, , drop = TRUE]
imp_lasso <- abs(lasso_coef)
all_feats[[3]] <- top_features(imp_lasso[imp_lasso > 0], "LASSO")
cat("  nonzero coefficients:", sum(imp_lasso > 0), "\n")

# ---------- 4. Elastic Net ----------
cat("[4] Elastic Net...\n")
set.seed(42)
cv_enet <- cv.glmnet(X_train, y_train, family = "binomial", alpha = 0.5)
enet_coef <- coef(cv_enet, s = "lambda.min")[-1, , drop = TRUE]
imp_enet <- abs(enet_coef)
all_feats[[4]] <- top_features(imp_enet[imp_enet > 0], "ENET")
cat("  nonzero coefficients:", sum(imp_enet > 0), "\n")

# ---------- 5. XGBoost ----------
cat("[5] XGBoost...\n")
set.seed(42)
dtrain <- xgb.DMatrix(data = X_train, label = y_train)
xgb <- xgb.train(
  params = list(objective = "binary:logistic", eval_metric = "logloss",
                max_depth = 4, eta = 0.1, nthread = 2),
  data = dtrain, nrounds = 100, verbose = 0
)
imp_xgb <- xgb.importance(model = xgb)
all_feats[[5]] <- data.frame(
  gene  = imp_xgb$Feature,
  imp   = imp_xgb$Gain,
  model = "XGB",
  stringsAsFactors = FALSE
)[1:30, ]
cat("  top gene:", all_feats[[5]]$gene[1], "\n")

# ---------- 6. Gradient Boosting ----------
cat("[6] Gradient Boosting...\n")
set.seed(42)
df_gbm <- as.data.frame(X_train); df_gbm$y <- y_train
gbm_fit <- gbm(y ~ ., data = df_gbm, distribution = "bernoulli",
               n.trees = 200, interaction.depth = 3, verbose = FALSE)
imp_gbm <- summary(gbm_fit, plotit = FALSE)
all_feats[[6]] <- data.frame(
  gene  = as.character(imp_gbm$var),
  imp   = imp_gbm$rel.inf,
  model = "GBM",
  stringsAsFactors = FALSE
)[1:30, ]
cat("  top gene:", all_feats[[6]]$gene[1], "\n")

# ---------- 7. Ranger (fast RF) ----------
cat("[7] Ranger...\n")
set.seed(42)
ran <- ranger(x = X_train, y = as.factor(y_train),
              num.trees = 500, importance = "impurity")
imp_ran <- ran$variable.importance
all_feats[[7]] <- top_features(imp_ran, "Ranger")
cat("  top gene:", all_feats[[7]]$gene[1], "\n")

# ---------- 8. Deep learning (simple keras-free NN via nnet) ----------
cat("[8] Neural Network...\n")
set.seed(42)
library(nnet)
nn <- nnet(x = X_train, y = as.factor(y_train),
           size = 16, decay = 5e-4, maxit = 300, trace = FALSE)
# Approximate importance: absolute value of input→hidden weights
w1 <- nn$wts[1:(ncol(X_train) * 16)]
w_mat <- matrix(w1, nrow = ncol(X_train), ncol = 16)
imp_nn <- rowMeans(abs(w_mat))
names(imp_nn) <- colnames(X_train)
all_feats[[8]] <- top_features(imp_nn, "NN")
cat("  top gene:", all_feats[[8]]$gene[1], "\n")

# ---------- Consensus via RRF (Robust Rank Aggregation) ----------
cat("\n[9] Computing RRF consensus...\n")
feat_df <- do.call(rbind, all_feats)
# Build ranked lists per model
models <- unique(feat_df$model)
rank_lists <- lapply(models, function(m) {
  d <- feat_df[feat_df$model == m, ]
  d <- d[order(-d$imp), ]
  d$gene[1:min(30, nrow(d))]
})
names(rank_lists) <- models

# RRF score: sum over models of 1/(k + rank)
k <- 60
all_genes <- unique(unlist(rank_lists))
rrf_scores <- sapply(all_genes, function(g) {
  sum(sapply(rank_lists, function(rl) {
    pos <- which(rl == g)
    if (length(pos) == 0) 0 else 1 / (k + pos[1])
  }))
})
model_support <- sapply(all_genes, function(g) {
  sum(sapply(rank_lists, function(rl) g %in% rl))
})
best_rank <- sapply(all_genes, function(g) {
  positions <- sapply(rank_lists, function(rl) {
    pos <- which(rl == g); if (length(pos)) pos[1] else NA
  })
  min(positions, na.rm = TRUE)
})

consensus <- data.frame(
  Gene          = all_genes,
  Model_Support = model_support,
  Best_Rank     = best_rank,
  RRF_Score     = rrf_scores,
  stringsAsFactors = FALSE
)
consensus <- consensus[order(-consensus$RRF_Score), ]
consensus$Consensus_Rank <- seq_len(nrow(consensus))

# Take top 10 for comparison
top10_ml <- head(consensus, 10)
cat("\n=== ML TOP 10 ===\n")
print(top10_ml)

write.csv(consensus, file.path(OUT_DIR, "15_ml_consensus_all.csv"),
          row.names = FALSE)
write.csv(top10_ml, file.path(OUT_DIR, "15_ml_top10.csv"),
          row.names = FALSE)

# ---------- Compare with DEA-WGCNA top 10 ----------
dea_top10 <- read.csv(file.path(OUT_DIR, "13_top10_candidates.csv"))
dea_genes <- dea_top10$gene
ml_genes  <- top10_ml$Gene

overlap <- intersect(ml_genes, dea_genes)
cat("\n=== OVERLAP ===")
cat("\nML top 10 ∩ DEA-WGCNA top 10:", length(overlap), "genes\n")
if (length(overlap)) cat("  ", paste(overlap, collapse=", "), "\n")

# ---------- Merge strategy ----------
# Tier S: in both
# Tier A: ML-only
# Tier B: DEA-WGCNA-only
merged <- data.frame(
  gene     = c(overlap,
               setdiff(ml_genes, dea_genes),
               setdiff(dea_genes, ml_genes)),
  source   = c(rep("Both", length(overlap)),
               rep("ML-only", length(setdiff(ml_genes, dea_genes))),
               rep("DEA-WGCNA-only", length(setdiff(dea_genes, ml_genes)))),
  tier     = c(rep("Tier S", length(overlap)),
               rep("Tier A", length(setdiff(ml_genes, dea_genes))),
               rep("Tier B", length(setdiff(dea_genes, ml_genes)))),
  stringsAsFactors = FALSE
)
# Attach ML RRF rank and DEA kME where available
merged <- merged %>%
  left_join(top10_ml %>% select(gene = Gene, ML_Rank = Consensus_Rank,
                                 RRF_Score, Model_Support),
            by = "gene") %>%
  left_join(dea_top10 %>% select(gene, kME, GS_AD,
                                  DEA_logFC = logFC_5281,
                                  DEA_adjp  = adj.P.Val_5281),
            by = "gene")

write.csv(merged, file.path(OUT_DIR, "15_merged_candidates.csv"),
          row.names = FALSE)

cat("\n=== MERGED CANDIDATES ===\n")
print(merged)

# ---------- Plots ----------
# Venn-style bar: category counts
bar_df <- data.frame(
  category = c("Both (Tier S)", "ML-only (Tier A)", "DEA-WGCNA-only (Tier B)"),
  n = c(length(overlap),
        length(setdiff(ml_genes, dea_genes)),
        length(setdiff(dea_genes, ml_genes)))
)
bar_df$category <- factor(bar_df$category, levels = bar_df$category)
p1 <- ggplot(bar_df, aes(category, n, fill = category)) +
  geom_col() +
  geom_text(aes(label = n), vjust = -0.4, size = 5) +
  scale_fill_manual(values = c("#1a9850", "#fc8d59", "#4575b4"),
                    guide = "none") +
  labs(title = "ML vs DEA-WGCNA top-10 overlap",
       x = NULL, y = "Number of genes") +
  theme_bw(base_size = 11)
png(file.path(PLOT_DIR, "15_ml_comparison.png"),
    width = 8*150, height = 5*150, res = 150)
print(p1); dev.off()
cat("\n  saved: 15_ml_comparison\n")

cat("\nSaved:\n")
for (f in c("15_ml_consensus_all.csv","15_ml_top10.csv",
            "15_merged_candidates.csv","plots/15_ml_comparison.png")) {
  p <- file.path(OUT_DIR, f)
  cat(sprintf("  %-38s exists=%s size=%.1f KB\n",
              f, file.exists(p), file.info(p)$size/1024))
}