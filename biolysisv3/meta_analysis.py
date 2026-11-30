"""
================================================================================
STEP 1: METADATA ANALYSIS (Label Construction)
STEP 2: SUPERVISED ML GENE DISCOVERY (7 Models + RRF)
================================================================================
"""

import os
import warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

from sklearn.model_selection import train_test_split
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
# STEP 1: METADATA ANALYSIS — BUILD THE LABEL TABLE
# =============================================================================
print("=" * 80)
print("STEP 1: METADATA ANALYSIS (Label Construction)")
print("=" * 80)

# --- 1a. Load the metadata file ---
labels_df = pd.read_csv(LABELS_FILE)
print(f"\n[1a] Loaded labels.csv: {len(labels_df)} rows")
print(f"     Columns: {labels_df.columns.tolist()}")
print(f"\n     First 5 rows:")
print(labels_df.head().to_string(index=False))

# --- 1b. Inspect label distribution ---
print(f"\n[1b] Label distribution in metadata:")
print(labels_df["label"].value_counts())
print(f"     Datasets in metadata: {labels_df['gse_id'].nunique()}")
print(f"     Per-dataset label counts:")
print(labels_df.groupby(["gse_id", "label"]).size().unstack(fill_value=0))

# --- 1c. Clean sample IDs for matching ---
labels_df["sample_id_clean"] = (
    labels_df["sample_id"]
    .astype(str)
    .str.replace('"', "", regex=False)
    .str.replace("'", "", regex=False)
    .str.strip()
)

# =============================================================================
# STEP 1d: MATCH LABELS TO EXPRESSION SAMPLES
# =============================================================================
print("\n" + "=" * 80)
print("STEP 1d: MATCHING LABELS TO EXPRESSION SAMPLES")
print("=" * 80)

mapped_files = [
    f for f in os.listdir(MAPPED_DIR) if f.endswith("_mapped_expression.csv")
]
print(f"\nFound {len(mapped_files)} expression files.")

all_data = []
matching_report = []

for f in mapped_files:
    gse_id = f.replace("_mapped_expression.csv", "")
    df = pd.read_csv(os.path.join(MAPPED_DIR, f), index_col=0)

    if df.shape[0] == 0:
        matching_report.append(
            {
                "Dataset": gse_id,
                "Expression_Samples": df.shape[1],
                "Matched_Labeled": 0,
                "AD": 0,
                "Control": 0,
                "Status": "SKIPPED (0 genes)",
            }
        )
        continue

    df_t = df.T
    df_t["sample_id_clean"] = (
        df_t.index.astype(str)
        .str.replace('"', "", regex=False)
        .str.replace("'", "", regex=False)
        .str.strip()
    )

    # Match to metadata
    gse_labels = labels_df[labels_df["gse_id"] == gse_id][["sample_id_clean", "label"]]
    merged = df_t.merge(gse_labels, on="sample_id_clean", how="inner")

    n_matched = len(merged)
    n_ad = int((merged["label"] == 1).sum()) if n_matched > 0 else 0
    n_ctrl = int((merged["label"] == 0).sum()) if n_matched > 0 else 0

    matching_report.append(
        {
            "Dataset": gse_id,
            "Expression_Samples": df.shape[1],
            "Matched_Labeled": n_matched,
            "AD": n_ad,
            "Control": n_ctrl,
            "Status": "OK",
        }
    )

    if n_matched > 0:
        merged["dataset"] = gse_id
        merged = merged.set_index("sample_id_clean")
        merged = merged.drop(columns=["sample_id_clean"], errors="ignore")
        all_data.append(merged)

# Print matching report
print("\n[1e] Label Matching Report:")
report_df = pd.DataFrame(matching_report)
print(report_df.to_string(index=False))

# =============================================================================
# STEP 1f: BUILD FINAL COMBINED DATASET
# =============================================================================
print("\n" + "=" * 80)
print("STEP 1f: FINAL COMBINED DATASET")
print("=" * 80)

combined_df = pd.concat(all_data, ignore_index=False)
META = ["sample_id", "label", "dataset"]
gene_cols = [c for c in combined_df.columns if c not in META]
combined_df[gene_cols] = combined_df[gene_cols].fillna(0.0)

X = combined_df[gene_cols].values.astype(np.float32)
y = combined_df["label"].values.astype(int)

print(f"\nFinal dataset:")
print(f"  Total samples: {len(X)}")
print(f"  Genes: {X.shape[1]}")
print(f"  AD samples: {int((y==1).sum())}")
print(f"  Control samples: {int((y==0).sum())}")
print(f"  Datasets: {combined_df['dataset'].nunique()}")

# =============================================================================
# STEP 2: SUPERVISED ML — TRAIN 7 MODELS
# =============================================================================
print("\n" + "=" * 80)
print("STEP 2: SUPERVISED ML — TRAIN 7 MODELS")
print("=" * 80)

# Stratified split by dataset + label
indices = np.arange(len(combined_df))
strata = combined_df["dataset"].astype(str) + "_" + combined_df["label"].astype(str)
tr, te = train_test_split(
    indices, test_size=TEST_SIZE, random_state=SEED, stratify=strata
)

train_df = combined_df.iloc[tr]
test_df = combined_df.iloc[te]

Xtr_raw = X[tr].copy()
Xte_raw = X[te].copy()

# Per-dataset normalization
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

print(f"\nTrain: {Xtr.shape}, Test: {Xte.shape}")
print(f"Train AD: {int((ytr==1).sum())}, Control: {int((ytr==0).sum())}")
print(f"Test AD: {int((yte==1).sum())}, Control: {int((yte==0).sum())}")

# --- Train models ---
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

f_scores, _ = f_classif(Xtr, ytr)
f_scores = np.nan_to_num(f_scores, nan=0.0)

model_results = {}
model_performance = []

for name, model in models.items():
    print(f"\n--- Training {name} ---")
    model.fit(Xtr, ytr)

    y_pred = model.predict(Xte)
    y_proba = model.predict_proba(Xte)[:, 1]

    auc = roc_auc_score(yte, y_proba)
    acc = accuracy_score(yte, y_pred)
    f1 = f1_score(yte, y_pred)

    print(f"  Test AUC: {auc:.4f} | Acc: {acc:.4f} | F1: {f1:.4f}")

    if name in ["XGBoost", "LightGBM", "RandomForest", "DecisionTree"]:
        importances = model.feature_importances_
    elif name == "NaiveBayes":
        importances = np.abs(model.theta_[1] - model.theta_[0])
    else:
        importances = f_scores

    top_idx = np.argsort(importances)[::-1][:TOP_K]
    top_genes = [gene_cols[i] for i in top_idx]
    model_results[name] = top_genes

    model_performance.append(
        {"Model": name, "Test AUC": auc, "Test Accuracy": acc, "Test F1": f1}
    )
    print(f"  Top 10: {top_genes}")

# =============================================================================
# STEP 3: RECIPROCAL RANK FUSION (RRF)
# =============================================================================
print("\n" + "=" * 80)
print("STEP 3: RECIPROCAL RANK FUSION (RRF)")
print("=" * 80)

num_models = len(model_results)
rrf_scores, appearances, best_rank = {}, {}, {}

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

high_conf = results_df[results_df["Model_Support"] >= 4]
print(f"\nHigh Confidence Genes (>=4/7 models): {len(high_conf)}")
print(high_conf.to_string(index=False))

# =============================================================================
# STEP 4: SAVE
# =============================================================================
perf_df = pd.DataFrame(model_performance)
perf_df.to_csv(os.path.join(OUTPUT_DIR, "model_performance.csv"), index=False)
results_df.to_csv(os.path.join(OUTPUT_DIR, "rrf_consensus_full.csv"), index=False)
results_df.head(10).to_csv(
    os.path.join(OUTPUT_DIR, "top10_consensus_genes.csv"), index=False
)
pd.DataFrame(
    [{"Model": k, "Top10_Genes": ", ".join(v)} for k, v in model_results.items()]
).to_csv(os.path.join(OUTPUT_DIR, "individual_model_top10.csv"), index=False)
report_df.to_csv(os.path.join(OUTPUT_DIR, "label_matching_report.csv"), index=False)

print(f"\n=== ALL RESULTS SAVED TO: {OUTPUT_DIR} ===")
