"""
================================================================================
SUPERVISED ML CONSENSUS GENE DISCOVERY
7 Models + Reciprocal Rank Fusion (RRF)
================================================================================
"""

import os
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import f_classif
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.neighbors import KNeighborsClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.tree import DecisionTreeClassifier
from sklearn.metrics import roc_auc_score, accuracy_score, f1_score
from xgboost import XGBClassifier
from lightgbm import LGBMClassifier

# =============================================================================
# CONFIGURATION
# =============================================================================
BASE = r"D:\Alzheimer"
MAPPED_DIR = os.path.join(BASE, "outputs", "03b_mapped_genes")
LABELS_FILE = os.path.join(BASE, "data", "labels.csv")
OUTPUT_DIR = os.path.join(BASE, "outputs", "ML_Consensus")
os.makedirs(OUTPUT_DIR, exist_ok=True)

SEED = 42
TEST_SIZE = 0.20
TOP_K = 10

# =============================================================================
# 1. DATA LOADING & PREPROCESSING
# =============================================================================
print("=" * 80)
print("LOADING AND PREPROCESSING DATA")
print("=" * 80)

mapped_files = [
    f for f in os.listdir(MAPPED_DIR) if f.endswith("_mapped_expression.csv")
]
labels_df = pd.read_csv(LABELS_FILE)

all_data = []
for f in mapped_files:
    gse_id = f.replace("_mapped_expression.csv", "")
    df = pd.read_csv(os.path.join(MAPPED_DIR, f), index_col=0)
    if df.shape[0] == 0:
        continue

    df_t = df.T
    gse_labels = labels_df[labels_df["gse_id"] == gse_id].copy()
    gse_labels["sample_id_clean"] = (
        gse_labels["sample_id"]
        .astype(str)
        .str.replace('"', "")
        .str.replace("'", "")
        .str.strip()
    )

    df_t["label"] = df_t.index.map(
        lambda x: (
            gse_labels[
                gse_labels["sample_id_clean"]
                == str(x).replace('"', "").replace("'", "").strip()
            ]["label"].values[0]
            if str(x).replace('"', "").replace("'", "").strip()
            in gse_labels["sample_id_clean"].values
            else np.nan
        )
    )
    df_t["dataset"] = gse_id
    df_t = df_t.dropna(subset=["label"])
    if len(df_t) > 0:
        all_data.append(df_t)

combined_df = pd.concat(all_data, ignore_index=False)
META = ["sample_id", "label", "dataset"]
gene_cols = [c for c in combined_df.columns if c not in META]
combined_df[gene_cols] = combined_df[gene_cols].fillna(0.0)

X = combined_df[gene_cols].values.astype(np.float32)
y = combined_df["label"].values.astype(int)

print(f"Total samples: {len(X)}, Genes: {X.shape[1]}")

# =============================================================================
# 2. TRAIN/TEST SPLIT (Stratified by Dataset + Label)
# =============================================================================
indices = np.arange(len(combined_df))
strata = combined_df["dataset"].astype(str) + "_" + combined_df["label"].astype(str)
tr, te = train_test_split(
    indices, test_size=TEST_SIZE, random_state=SEED, stratify=strata
)

train_df = combined_df.iloc[tr]
test_df = combined_df.iloc[te]

Xtr_raw = X[tr].copy()
Xte_raw = X[te].copy()

# Per-dataset Z-score normalization (train-only stats)
for ds in train_df["dataset"].unique():
    mask = (train_df["dataset"] == ds).values
    subset = train_df.loc[mask, gene_cols].values.astype(np.float32)
    mean = np.nan_to_num(subset.mean(axis=0), nan=0.0)
    std = np.nan_to_num(subset.std(axis=0), nan=1.0)
    std[std < 1e-8] = 1.0

    Xtr_raw[mask] = (Xtr_raw[mask] - mean) / std
    te_mask = (test_df["dataset"] == ds).values
    if te_mask.sum() > 0:
        Xte_raw[te_mask] = (Xte_raw[te_mask] - mean) / std

Xtr = np.nan_to_num(Xtr_raw, nan=0.0, posinf=0.0, neginf=0.0)
Xte = np.nan_to_num(Xte_raw, nan=0.0, posinf=0.0, neginf=0.0)
ytr = y[tr]
yte = y[te]

print(f"Train: {Xtr.shape}, Test: {Xte.shape}")

# =============================================================================
# 3. TRAIN 7 ML MODELS & EXTRACT TOP GENES
# =============================================================================
print("\n" + "=" * 80)
print("TRAINING 7 MODELS")
print("=" * 80)

models = {
    "XGBoost": XGBClassifier(
        n_estimators=100,
        max_depth=3,
        learning_rate=0.1,
        random_state=SEED,
        eval_metric="logloss",
        use_label_encoder=False,
    ),
    "LightGBM": LGBMClassifier(
        n_estimators=100, max_depth=3, learning_rate=0.1, random_state=SEED, verbose=-1
    ),
    "RandomForest": RandomForestClassifier(
        n_estimators=100, max_depth=10, random_state=SEED, n_jobs=-1
    ),
    "DecisionTree": DecisionTreeClassifier(max_depth=5, random_state=SEED),
    "SVM_RBF": SVC(kernel="rbf", probability=True, random_state=SEED),
    "KNN": KNeighborsClassifier(n_neighbors=5, n_jobs=-1),
    "NaiveBayes": GaussianNB(),
}

# Pre-calculate ANOVA F-scores (for SVM/KNN which lack native importance)
f_scores, _ = f_classif(Xtr, ytr)
f_scores = np.nan_to_num(f_scores, nan=0.0)

model_results = {}
model_performance = []

for name, model in models.items():
    print(f"\n--- Training {name} ---")
    model.fit(Xtr, ytr)

    # Get predictions
    y_pred = model.predict(Xte)
    y_proba = model.predict_proba(Xte)[:, 1]
    auc = roc_auc_score(yte, y_proba)
    acc = accuracy_score(yte, y_pred)
    f1 = f1_score(yte, y_pred)

    print(f"  Test AUC: {auc:.4f} | Acc: {acc:.4f} | F1: {f1:.4f}")

    # Extract feature importance
    if name in ["XGBoost", "LightGBM", "RandomForest", "DecisionTree"]:
        importances = model.feature_importances_
    elif name == "NaiveBayes":
        importances = np.abs(model.theta_[1] - model.theta_[0])
    else:  # SVM, KNN
        importances = f_scores

    # Top K genes
    top_idx = np.argsort(importances)[::-1][:TOP_K]
    top_genes = [gene_cols[i] for i in top_idx]
    model_results[name] = top_genes

    model_performance.append(
        {"Model": name, "Test AUC": auc, "Test Accuracy": acc, "Test F1": f1}
    )

    print(f"  Top 10: {top_genes}")

# =============================================================================
# 4. RECIPROCAL RANK FUSION (RRF)
# =============================================================================
print("\n" + "=" * 80)
print("RECIPROCAL RANK FUSION (RRF)")
print("=" * 80)

num_models = len(model_results)
rrf_scores = {}
appearances = {}
best_rank = {}

for genes in model_results.values():
    for g in genes:
        rrf_scores[g] = 0.0
        appearances[g] = 0
        best_rank[g] = 999

for model_name, gene_list in model_results.items():
    for rank, gene in enumerate(gene_list, start=1):
        if rank <= TOP_K:
            rrf_scores[gene] += 1.0 / (60.0 + rank)
            appearances[gene] += 1
            if rank < best_rank[gene]:
                best_rank[gene] = rank

results_df = pd.DataFrame(
    {
        "Gene": list(rrf_scores.keys()),
        "Model_Support": [appearances[g] for g in rrf_scores.keys()],
        "Best_Rank": [best_rank[g] for g in rrf_scores.keys()],
        "RRF_Score": [rrf_scores[g] for g in rrf_scores.keys()],
    }
)

results_df = results_df.sort_values(
    by=["RRF_Score", "Model_Support", "Best_Rank"], ascending=[False, False, True]
).reset_index(drop=True)

results_df["Consensus_Rank"] = results_df.index + 1

print("\nTop 20 Consensus Genes:")
print(results_df.head(20).to_string(index=False))

# High confidence (>=4 out of 7 models)
high_conf = results_df[results_df["Model_Support"] >= 4]
print(f"\nHigh Confidence Genes (>=4/7 models): {len(high_conf)}")
print(high_conf.to_string(index=False))

# =============================================================================
# 5. SAVE RESULTS
# =============================================================================
print("\n" + "=" * 80)
print("SAVING RESULTS")
print("=" * 80)

# Model performance
perf_df = pd.DataFrame(model_performance)
perf_df.to_csv(os.path.join(OUTPUT_DIR, "model_performance.csv"), index=False)

# Full RRF ranking
results_df.to_csv(os.path.join(OUTPUT_DIR, "rrf_consensus_full.csv"), index=False)

# Top 10
top10_df = results_df.head(10).copy()
top10_df.to_csv(os.path.join(OUTPUT_DIR, "top10_consensus_genes.csv"), index=False)

# Individual model results
model_df = pd.DataFrame(
    [
        {"Model": name, "Top10_Genes": ", ".join(genes)}
        for name, genes in model_results.items()
    ]
)
model_df.to_csv(os.path.join(OUTPUT_DIR, "individual_model_top10.csv"), index=False)

print(f"\nResults saved to: {OUTPUT_DIR}")
print("\nFiles created:")
print("  1. model_performance.csv        - AUC/Acc/F1 for all 7 models")
print("  2. rrf_consensus_full.csv       - Full RRF ranking")
print("  3. top10_consensus_genes.csv    - Top 10 final signature")
print("  4. individual_model_top10.csv   - Raw top 10s per model")

print("\n" + "=" * 80)
print("=== FINAL TOP 10 CONSENSUS GENES ===")
print("=" * 80)
for _, row in top10_df.iterrows():
    print(
        f"{int(row['Consensus_Rank']):2d}. {row['Gene']:<15} "
        f"Support: {row['Model_Support']}/{num_models} | "
        f"RRF: {row['RRF_Score']:.4f}"
    )
