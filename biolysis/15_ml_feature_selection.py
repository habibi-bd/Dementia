# =============================================================
# Script: biolysis/15_ml_feature_selection.py
# 13 ML models + RRF consensus + merge with DEA-WGCNA top 10
# =============================================================

import os, warnings, numpy as np, pandas as pd
from pathlib import Path

warnings.filterwarnings("ignore")

from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.svm import SVC
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.tree import DecisionTreeClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score
from xgboost import XGBClassifier
from lightgbm import LGBMClassifier
import GEOparse

SCRIPT_DIR = Path(__file__).resolve().parent
OUT_DIR = SCRIPT_DIR / "outputs"
PLOT_DIR = OUT_DIR / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

# ============================================================
# 1. Load and map probes -> genes
# ============================================================
print("[1] Loading GSE5281 data...")
expr = pd.read_csv(OUT_DIR / "03_gse5281_expression.csv", index_col=0)
meta = pd.read_csv(OUT_DIR / "03_gse5281_metadata.csv")

gpl = GEOparse.get_GEO(
    filepath=str(SCRIPT_DIR.parent / "data" / "gpl" / "GPL570.soft"), silent=True
)
gpl_table = gpl.table[["ID", "Gene Symbol"]].dropna()
gpl_table.columns = ["probe_id", "symbol"]
gpl_table["symbol"] = (
    gpl_table["symbol"].astype(str).str.split("///").str[0].str.strip()
)
gpl_table = gpl_table[gpl_table["symbol"] != ""]

expr = expr.reset_index().rename(columns={"index": "probe_id"})
expr = expr.merge(gpl_table, on="probe_id", how="inner")
sample_cols = [c for c in expr.columns if c not in ("probe_id", "symbol")]
expr["mean_expr"] = expr[sample_cols].mean(axis=1)
expr = expr.sort_values(["symbol", "mean_expr"], ascending=[True, False])
expr = expr.drop_duplicates("symbol", keep="first")
expr_genes = expr.set_index("symbol")[sample_cols]
print(
    f"  Gene-level matrix: {expr_genes.shape[0]} genes x {expr_genes.shape[1]} samples"
)

meta = meta.set_index("geo_accession").loc[expr_genes.columns]
y = (meta["disease_state"] == "AD").astype(int).values
X = expr_genes.T.values
print(f"  Class balance: AD={y.sum()}, Control={len(y)-y.sum()}")

# ============================================================
# 2. Preprocess: variance filter + scale
# ============================================================
print("\n[2] Preprocessing...")
top_genes_idx = np.argsort(X.var(axis=0))[::-1][:5000]
X = X[:, top_genes_idx]
gene_names = expr_genes.index.values[top_genes_idx]
X = StandardScaler().fit_transform(X)
print(f"  Using top {X.shape[1]} variable genes")

X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.3, random_state=42, stratify=y
)

# ============================================================
# 3. Train 13 ML models + extract feature importance
# ============================================================
print("\n[3] Training 13 ML models...")
all_features = {}


def top_features(imp, n=30):
    idx = np.argsort(imp)[::-1][:n]
    return [(gene_names[i], float(imp[i])) for i in idx]


def report_auc(model, name):
    try:
        auc = roc_auc_score(y_test, model.predict_proba(X_test)[:, 1])
        print(f"    AUC: {auc:.3f}")
    except Exception:
        print("    AUC: n/a")


# --- 1. XGBoost ---
print("  [1] XGBoost")
xgb = XGBClassifier(
    n_estimators=100,
    max_depth=4,
    learning_rate=0.1,
    use_label_encoder=False,
    eval_metric="logloss",
    random_state=42,
    n_jobs=-1,
)
xgb.fit(X_train, y_train)
all_features["XGBoost"] = top_features(xgb.feature_importances_)
report_auc(xgb, "XGBoost")

# --- 2. LightGBM ---
print("  [2] LightGBM")
lgbm = LGBMClassifier(
    n_estimators=100,
    max_depth=4,
    learning_rate=0.1,
    random_state=42,
    n_jobs=-1,
    verbosity=-1,
)
lgbm.fit(X_train, y_train)
all_features["LightGBM"] = top_features(lgbm.feature_importances_)
report_auc(lgbm, "LightGBM")

# --- 3. Random Forest ---
print("  [3] Random Forest")
rf = RandomForestClassifier(n_estimators=500, random_state=42, n_jobs=-1)
rf.fit(X_train, y_train)
all_features["RandomForest"] = top_features(rf.feature_importances_)
report_auc(rf, "RandomForest")

# --- 4. SVM (RBF) ---
print("  [4] SVM (RBF)")
svm_rbf = SVC(kernel="rbf", probability=True, random_state=42)
svm_rbf.fit(X_train, y_train)
# RBF SVM has no direct feature importance; use permutation importance
from sklearn.inspection import permutation_importance

perm = permutation_importance(
    svm_rbf, X_test, y_test, n_repeats=5, random_state=42, n_jobs=-1
)
all_features["SVM_RBF"] = top_features(perm.importances_mean)
report_auc(svm_rbf, "SVM_RBF")

# --- 5. KNN ---
print("  [5] KNN")
knn = KNeighborsClassifier(n_neighbors=7, weights="distance")
knn.fit(X_train, y_train)
perm = permutation_importance(
    knn, X_test, y_test, n_repeats=5, random_state=42, n_jobs=-1
)
all_features["KNN"] = top_features(perm.importances_mean)
report_auc(knn, "KNN")

# --- 6. Naive Bayes ---
 
print("  [6] Naive Bayes")
nb = GaussianNB()
nb.fit(X_train, y_train)
# GaussianNB stores per-class means and variances.
# theta_ has shape (n_classes, n_features) or (n_classes,) if 1 feature
# var_ has the same shape. Ensure both are (n_classes, n_features).
theta = np.asarray(nb.theta_).reshape(2, -1)   # force (2, n_features)
var   = np.asarray(nb.var_).reshape(2, -1)
nb_imp = np.abs(theta[1] - theta[0]) / (var[0] + var[1] + 1e-9)
assert nb_imp.shape[0] == X.shape[1], \
    f"NB importance length {nb_imp.shape[0]} != n_features {X.shape[1]}"
all_features["NaiveBayes"] = top_features(nb_imp)
report_auc(nb, "NaiveBayes")

# --- 7. Decision Tree ---
print("  [7] Decision Tree")
dt = DecisionTreeClassifier(max_depth=5, random_state=42)
dt.fit(X_train, y_train)
all_features["DecisionTree"] = top_features(dt.feature_importances_)
report_auc(dt, "DecisionTree")

# --- 8. Gradient Boosting ---
print("  [8] Gradient Boosting")
gbm = GradientBoostingClassifier(n_estimators=200, max_depth=3, random_state=42)
gbm.fit(X_train, y_train)
all_features["GBM"] = top_features(gbm.feature_importances_)
report_auc(gbm, "GBM")

# --- 9. SVM (linear) ---
print("  [9] SVM (linear)")
svm_lin = SVC(kernel="linear", probability=True, random_state=42)
svm_lin.fit(X_train, y_train)
all_features["SVM_linear"] = top_features(np.abs(svm_lin.coef_[0]))
report_auc(svm_lin, "SVM_linear")

# --- 10. LASSO ---
print("  [10] LASSO")
lasso = LogisticRegression(
    penalty="l1", solver="liblinear", C=0.05, random_state=42, max_iter=2000
)
lasso.fit(X_train, y_train)
lasso_w = np.abs(lasso.coef_[0])
nz = (lasso_w > 0).sum()
all_features["LASSO"] = top_features(lasso_w, n=max(nz, 30))
print(f"    Nonzero coefficients: {nz}")
report_auc(lasso, "LASSO")

# --- 11. Elastic Net ---
print("  [11] Elastic Net")
enet = LogisticRegression(
    penalty="elasticnet",
    solver="saga",
    l1_ratio=0.5,
    C=0.05,
    random_state=42,
    max_iter=2000,
)
enet.fit(X_train, y_train)
enet_w = np.abs(enet.coef_[0])
nz = (enet_w > 0).sum()
all_features["ElasticNet"] = top_features(enet_w, n=max(nz, 30))
print(f"    Nonzero coefficients: {nz}")
report_auc(enet, "ElasticNet")

# --- 12. Neural Network ---
print("  [12] Neural Network (MLP)")
nn = MLPClassifier(
    hidden_layer_sizes=(64,), max_iter=500, random_state=42, early_stopping=True
)
nn.fit(X_train, y_train)
all_features["NeuralNet"] = top_features(np.abs(nn.coefs_[0]).mean(axis=1))
report_auc(nn, "NeuralNet")

# --- 13. Logistic Regression (plain) ---
print("  [13] Logistic Regression")
lr = LogisticRegression(max_iter=2000, random_state=42)
lr.fit(X_train, y_train)
all_features["LogReg"] = top_features(np.abs(lr.coef_[0]))
report_auc(lr, "LogReg")

# ============================================================
# 4. RRF consensus
# ============================================================
print("\n[4] Computing RRF consensus...")
rank_lists = {m: [g for g, _ in f[:30]] for m, f in all_features.items()}

k = 60
all_genes = set()
for rl in rank_lists.values():
    all_genes.update(rl)

rows = []
for gene in all_genes:
    rrf, support, ranks = 0.0, 0, []
    for rl in rank_lists.values():
        if gene in rl:
            r = rl.index(gene) + 1
            rrf += 1.0 / (k + r)
            support += 1
            ranks.append(r)
    rows.append(
        {
            "Gene": gene,
            "Model_Support": support,
            "Best_Rank": min(ranks) if ranks else 999,
            "RRF_Score": rrf,
        }
    )

consensus = (
    pd.DataFrame(rows).sort_values("RRF_Score", ascending=False).reset_index(drop=True)
)
consensus["Consensus_Rank"] = consensus.index + 1

top10_ml = consensus.head(10)
print("\n=== ML TOP 10 (13 models) ===")
print(top10_ml.to_string(index=False))

consensus.to_csv(OUT_DIR / "15_ml_consensus_all.csv", index=False)
top10_ml.to_csv(OUT_DIR / "15_ml_top10.csv", index=False)

# ============================================================
# 5. Compare with DEA-WGCNA top 10
# ============================================================
print("\n[5] Comparing with DEA-WGCNA top 10...")
dea_top10 = pd.read_csv(OUT_DIR / "13_top10_candidates.csv")
dea_genes = dea_top10["gene"].tolist()
ml_genes = top10_ml["Gene"].tolist()

overlap = [g for g in ml_genes if g in dea_genes]
print(f"  ML top 10 ∩ DEA-WGCNA top 10: {len(overlap)} genes")
if overlap:
    print(f"  Overlapping genes: {', '.join(overlap)}")

# ============================================================
# 6. Merge into tiers
# ============================================================
merged = []
for g in overlap:
    merged.append({"gene": g, "tier": "Tier S (both)"})
for g in ml_genes:
    if g not in overlap:
        merged.append({"gene": g, "tier": "Tier A (ML-only)"})
for g in dea_genes:
    if g not in overlap:
        merged.append({"gene": g, "tier": "Tier B (DEA-WGCNA-only)"})
merged = pd.DataFrame(merged)

merged = merged.merge(top10_ml, left_on="gene", right_on="Gene", how="left")
merged = merged.drop(columns=["Gene"]).rename(
    columns={
        "Consensus_Rank": "ML_Rank",
        "RRF_Score": "ML_RRF",
        "Model_Support": "ML_ModelSupport",
    }
)
merged = merged.merge(
    dea_top10[["gene", "kME", "GS_AD", "logFC_5281", "adj.P.Val_5281"]],
    on="gene",
    how="left",
)
merged = merged.sort_values(["tier", "ML_Rank"])
merged.to_csv(OUT_DIR / "15_merged_candidates.csv", index=False)

print("\n=== MERGED CANDIDATES ===")
print(merged.to_string(index=False))

# ============================================================
# 7. Plots
# ============================================================
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

print("\n[6] Generating plots...")

# Overlap bar
fig, ax = plt.subplots(figsize=(7, 4))
cats = ["Both (Tier S)", "ML-only (Tier A)", "DEA-WGCNA-only (Tier B)"]
counts = [
    len(overlap),
    len([g for g in ml_genes if g not in overlap]),
    len([g for g in dea_genes if g not in overlap]),
]
colors = ["#1a9850", "#fc8d59", "#4575b4"]
bars = ax.bar(cats, counts, color=colors)
ax.bar_label(bars, fontsize=11)
ax.set_ylabel("Number of genes")
ax.set_title("ML (13 models) vs DEA-WGCNA top-10 overlap")
plt.tight_layout()
plt.savefig(PLOT_DIR / "15_ml_comparison.png", dpi=150)
plt.close()
print("  saved: 15_ml_comparison.png")

# Top-10 bar
fig, ax = plt.subplots(figsize=(8, 5))
d = top10_ml.sort_values("RRF_Score")
ax.barh(d["Gene"], d["RRF_Score"], color="#d73027")
ax.set_xlabel("RRF Score")
ax.set_title("ML top-10 genes (13-model consensus)")
plt.tight_layout()
plt.savefig(PLOT_DIR / "15_ml_top10_rrf.png", dpi=150)
plt.close()
print("  saved: 15_ml_top10_rrf.png")

# ============================================================
# 8. Summary
# ============================================================
print("\n=== FINAL SUMMARY ===")
print(f"  ML top 10 ∩ DEA-WGCNA top 10: {len(overlap)} genes")
print(f"  Tier S (in both):           {len(overlap)}")
print(f"  Tier A (ML-only):           {len([g for g in ml_genes if g not in overlap])}")
print(
    f"  Tier B (DEA-WGCNA-only):    {len([g for g in dea_genes if g not in overlap])}"
)

print("\nSaved files:")
for f in [
    "15_ml_consensus_all.csv",
    "15_ml_top10.csv",
    "15_merged_candidates.csv",
    "plots/15_ml_comparison.png",
    "plots/15_ml_top10_rrf.png",
]:
    p = OUT_DIR / f
    print(f"  {f:<38} exists={p.exists()}")
