# =============================================================
# Script: biolysis/16_ml_validation.py
# Purpose: Validate ML top-10 genes across 6 cohorts
#          (reuses 12_final_validation_matrix.csv from R)
# =============================================================

import pandas as pd, numpy as np
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPT_DIR = Path(__file__).resolve().parent
OUT_DIR = SCRIPT_DIR / "outputs"
PLOT_DIR = OUT_DIR / "plots"

# ---------- Load existing per-cohort validation ----------
# 12_final_validation_matrix.csv already has per-(gene,dataset) limma stats
# for all 15 DEA-WGCNA candidates. We need the same for ML genes.
# But 12 only validated the DEA candidates; we need to re-pull for ML genes.

# Simplest path: reload GSE5281 for reference logFC, and use
# 15_ml_top10.csv as the candidate list.
ml_top10 = pd.read_csv(OUT_DIR / "15_ml_top10.csv")
ml_genes = ml_top10["Gene"].tolist()
print(f"ML top 10 genes: {', '.join(ml_genes)}")

# ---------- Load DEA on GSE5281 (to get 5281 logFC + adj.P for ML genes) ----------
dea_5281 = pd.read_csv(OUT_DIR / "04_limma_results.csv")
ml_in_5281 = dea_5281[dea_5281["gene"].isin(ml_genes)][
    ["gene", "logFC", "P.Value", "adj.P.Val"]
].copy()
ml_in_5281.columns = ["gene", "logFC_5281", "P.Value_5281", "adj.P.Val_5281"]

print("\nML genes in GSE5281 DEA table:")
print(ml_in_5281.to_string(index=False))

# ---------- Load WGCNA hub table (is ML gene a hub?) ----------
wgcna_hubs = pd.read_csv(OUT_DIR / "07_wgcna_hub_genes.csv")
ml_hub = wgcna_hubs[wgcna_hubs["gene"].isin(ml_genes)][
    ["gene", "module", "kME", "GS_AD"]
].copy()

print(f"\nML genes that are also WGCNA hubs: {len(ml_hub)}/10")
if len(ml_hub):
    print(ml_hub.to_string(index=False))

# ============================================================
# Re-run limma on 6 validation cohorts for the ML gene list
# ============================================================
# Import R functions via subprocess — or better: use pyGEOparse + statsmodels.
# Given the complexity, call the existing R script with a modified gene list.
import subprocess, os

# Write the ML gene list to a temporary file
ml_gene_file = OUT_DIR / "16_ml_gene_list.txt"
with open(ml_gene_file, "w") as f:
    f.write("\n".join(ml_genes))

# Create an R script that re-runs the 6-cohort validation
# using the ML gene list instead of the DEA candidate list
r_script = OUT_DIR / "16_ml_validation.R"
r_script.write_text(r"""
suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
SCRIPT_DIR <- args[1]
OUT_DIR    <- file.path(SCRIPT_DIR, "outputs")
DATA_DIR   <- file.path(SCRIPT_DIR, "..", "data", "matrix")
GPL_DIR    <- file.path(SCRIPT_DIR, "..", "data", "gpl")

ml_genes <- readLines(file.path(OUT_DIR, "16_ml_gene_list.txt"))
cat("Validating", length(ml_genes), "ML genes across 6 cohorts\n")

datasets <- list(
  list(gse="GSE1297", gpl="GPL96",  col="title",
       ad="Incipient|Moderate|Severe", ctrl="Control"),
  list(gse="GSE28146", gpl="GPL570", col="title",
       ad="Incipient|Moderate|Severe", ctrl="Control"),
  list(gse="GSE29378", gpl="GPL6947", col="title",
       ad="AD", ctrl="Control"),
  list(gse="GSE33000", gpl="GPL4372", col="characteristics_ch2.3",
       ad="alzheimer", ctrl="non[- ]?dement"),
  list(gse="GSE36980", gpl="GPL6244", col="title",
       ad="AD", ctrl="non-AD"),
  list(gse="GSE44770", gpl="GPL4372", col="characteristics_ch2",
       ad="disease: A|^A$", ctrl="disease: N|^N$")
)

clean_str <- function(x) gsub("\\s+"," ",trimws(gsub("\u00a0"," ",as.character(x))))

read_gpl <- function(p) {
  con <- if (grepl("\\.gz$", p)) gzfile(p,"rt") else file(p,"rt")
  lines <- readLines(con, warn=FALSE); close(con)
  if (any(grepl("!platform_table_begin", lines))) {
    s <- grep("!platform_table_begin", lines)+1
    e <- grep("!platform_table_end", lines)-1
    lines <- lines[s:e]
  } else {
    s <- grep("^ID\t", lines)[1]; if (!is.na(s)) lines <- lines[s:length(lines)]
  }
  fread(text=lines, sep="\t", header=TRUE, data.table=FALSE,
        quote="", showProgress=FALSE)
}

find_gpl <- function(id) {
  for (ext in c(".annot.gz",".annot",".soft.gz",".soft",
                ".annotation.csv",".txt.gz",".txt")) {
    p <- file.path(GPL_DIR, paste0(id, ext))
    if (file.exists(p)) return(p)
  }
  NULL
}

results <- list()
for (ds in datasets) {
  cat("Processing", ds$gse, "...\n")
  res <- tryCatch({
    f <- file.path(DATA_DIR, paste0(ds$gse, "_series_matrix.txt"))
    if (!file.exists(f)) stop("file not found")
    gse <- getGEO(filename=f, GSEMatrix=TRUE, getGPL=FALSE)
    expr <- exprs(gse); pheno <- pData(gse)
    if (!ds$col %in% colnames(pheno)) stop("column not found")
    v <- clean_str(pheno[[ds$col]])
    is_ad   <- grepl(ds$ad,   v, ignore.case=TRUE)
    is_ctrl <- grepl(ds$ctrl, v, ignore.case=TRUE)
    is_ad   <- is_ad   & !is_ctrl
    is_ctrl <- is_ctrl & !is_ad
    keep <- is_ad | is_ctrl
    expr <- expr[,keep,drop=FALSE]; pheno <- pheno[keep,,drop=FALSE]
    pheno$disease <- factor(ifelse(is_ad[keep],"AD","Control"),
                            levels=c("Control","AD"))
    if (max(expr, na.rm=TRUE) > 100) expr <- log2(expr+1)
    gpl_f <- find_gpl(ds$gpl)
    gpl <- read_gpl(gpl_f)
    id_col  <- intersect(c("ID","ID_REF","Probe_Id","probe_id"), colnames(gpl))[1]
    sym_col <- intersect(c("Gene Symbol","Gene symbol","Symbol",
                           "ILMN_Gene","gene_assignment"), colnames(gpl))[1]
    gpl_map <- data.frame(probe_id=as.character(gpl[[id_col]]),
                          symbol  =as.character(gpl[[sym_col]]),
                          stringsAsFactors=FALSE)
    gpl_map$symbol <- sub(" ?///.*$", "", gpl_map$symbol)
    gpl_map <- gpl_map[!is.na(gpl_map$symbol) &
                       gpl_map$symbol!="" & gpl_map$symbol!="---",]
    expr_df <- as.data.frame(expr); expr_df$probe_id <- rownames(expr_df)
    expr_df <- merge(gpl_map, expr_df, by="probe_id")
    expr_df$mean_expr <- rowMeans(expr_df[,colnames(expr)],na.rm=TRUE)
    expr_df <- expr_df[order(expr_df$symbol, -expr_df$mean_expr),]
    expr_df <- expr_df[!duplicated(expr_df$symbol),]
    expr_g <- as.matrix(expr_df[,colnames(expr)]); rownames(expr_g) <- expr_df$symbol
    design <- model.matrix(~ disease, data=pheno)
    fit <- eBayes(lmFit(expr_g, design))
    tt <- topTable(fit, coef="diseaseAD", number=Inf, sort.by="P")
    tt$gene <- rownames(tt)
    sub <- tt[tt$gene %in% ml_genes, c("gene","logFC","P.Value","adj.P.Val")]
    sub$dataset <- ds$gse
    cat("  ", nrow(sub), "/", length(ml_genes), "ML genes found\n")
    results[[ds$gse]] <- sub
    TRUE
  }, error=function(e) { cat("  ERROR:", conditionMessage(e), "\n"); FALSE })
}

if (length(results) > 0) {
  out <- do.call(rbind, results); rownames(out) <- NULL
  write.csv(out, file.path(OUT_DIR, "16_ml_validation.csv"), row.names=FALSE)
  cat("Saved: 16_ml_validation.csv\n")
}
""")

# Run the R script
print("\n[Running R validation of ML genes across 6 cohorts...]")
result = subprocess.run(
    ["Rscript", str(r_script), str(SCRIPT_DIR)], capture_output=True, text=True
)
print(result.stdout)
if result.returncode != 0:
    print("STDERR:", result.stderr)
    raise SystemExit("R script failed")

# ============================================================
# Load the R validation output and summarize
# ============================================================
val_ml = pd.read_csv(OUT_DIR / "16_ml_validation.csv")
val_ml = val_ml.merge(ml_in_5281[["gene", "logFC_5281"]], on="gene", how="left")
val_ml["same_direction"] = np.sign(val_ml["logFC"]) == np.sign(val_ml["logFC_5281"])
val_ml["replicated"] = val_ml["same_direction"] & (val_ml["P.Value"] < 0.05)
val_ml["replicated_fdr"] = val_ml["same_direction"] & (val_ml["adj.P.Val"] < 0.05)

summary = (
    val_ml.groupby("gene")
    .agg(
        n_datasets=("dataset", "nunique"),
        n_same_direction=("same_direction", "sum"),
        n_nominal_p=("replicated", "sum"),
        n_FDR=("replicated_fdr", "sum"),
        mean_logFC=("logFC", "mean"),
    )
    .reset_index()
    .sort_values(["n_FDR", "n_nominal_p", "n_same_direction"], ascending=False)
)

summary = summary.merge(
    ml_top10[["Gene", "Model_Support", "RRF_Score"]],
    left_on="gene",
    right_on="Gene",
    how="left",
)
summary = summary.drop(columns=["Gene"])
summary.to_csv(OUT_DIR / "16_ml_validation_summary.csv", index=False)

print("\n=== ML GENE VALIDATION SUMMARY ===")
print(summary.to_string(index=False))

# ============================================================
# Heatmap: ML genes × 6 cohorts
# ============================================================
heat = val_ml.copy()
heat["sig_label"] = np.where(
    heat["replicated_fdr"],
    "FDR<0.05",
    np.where(
        heat["replicated"],
        "p<0.05",
        np.where(heat["same_direction"], "dir only", "opposite"),
    ),
)

# Order by gene summary rank
gene_order = summary["gene"].tolist()
heat["gene"] = pd.Categorical(heat["gene"], categories=gene_order[::-1], ordered=True)

# Build manual color matrix
color_map = {
    "FDR<0.05": "#1a9850",
    "p<0.05": "#a6d96a",
    "dir only": "#fee08b",
    "opposite": "#d73027",
}
grid = np.zeros((len(gene_order), heat["dataset"].nunique()))
datasets = sorted(heat["dataset"].unique())
for i, g in enumerate(gene_order[::-1]):
    for j, d in enumerate(datasets):
        row = heat[(heat["gene"] == g) & (heat["dataset"] == d)]
        if len(row):
            label = row["sig_label"].iloc[0]
            grid[i, j] = {"FDR<0.05": 4, "p<0.05": 3, "dir only": 2, "opposite": 1}[
                label
            ]

fig, ax = plt.subplots(figsize=(9, 6))
from matplotlib.colors import ListedColormap

cmap = ListedColormap(["white", "#d73027", "#fee08b", "#a6d96a", "#1a9850"])
ax.imshow(grid, cmap=cmap, vmin=0, vmax=4, aspect="auto")
ax.set_xticks(range(len(datasets)))
ax.set_xticklabels(datasets, rotation=45, ha="right")
ax.set_yticks(range(len(gene_order)))
ax.set_yticklabels(gene_order[::-1])
for i in range(len(gene_order)):
    for j in range(len(datasets)):
        txt = ""
        row = heat[
            (heat["gene"] == gene_order[::-1][i]) & (heat["dataset"] == datasets[j])
        ]
        if len(row):
            txt = f"{row['logFC'].iloc[0]:.2f}"
        ax.text(j, i, txt, ha="center", va="center", fontsize=8)
ax.set_title("ML top-10 gene validation across 6 cohorts")
plt.tight_layout()
plt.savefig(PLOT_DIR / "16_ml_validation_heatmap.png", dpi=150)
plt.close()
print(f"\n  saved: 16_ml_validation_heatmap.png")

# ============================================================
# Final counts
# ============================================================
print("\n=== SUMMARY ===")
print(f"ML genes validated (FDR<0.05 in >=2 cohorts): {(summary['n_FDR']>=2).sum()}/10")
print(
    f"ML genes with >=3 nominal-p replications:     {(summary['n_nominal_p']>=3).sum()}/10"
)

print("\nSaved files:")
for f in [
    "16_ml_validation.csv",
    "16_ml_validation_summary.csv",
    "plots/16_ml_validation_heatmap.png",
]:
    print(f"  {f:<40} exists={(OUT_DIR / f).exists()}")
