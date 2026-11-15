"""
COMPLETE ML ANALYSIS WITH MAPPED GENES
Uses the mapped expression files (with gene symbols) for all downstream analysis
"""

import pandas as pd
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.model_selection import train_test_split, cross_val_score, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import (
    RandomForestClassifier,
    GradientBoostingClassifier,
    ExtraTreesClassifier,
    AdaBoostClassifier,
)
from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score, confusion_matrix
from collections import Counter
import warnings

warnings.filterwarnings("ignore")

BASE = Path(r"D:\Alzheimer")
MAPPED_DIR = BASE / "outputs" / "03b_mapped_genes"
LABELS_FILE = BASE / "data" / "labels.csv"
OUTPUT_DIR = BASE / "outputs" / "ml_with_mapped_genes"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("COMPLETE ML ANALYSIS WITH MAPPED GENES")
print("=" * 80)

# ============================================================
# 1. Load mapped expression files
# ============================================================

print("\n" + "=" * 80)
print("STEP 1: LOAD MAPPED EXPRESSION FILES")
print("=" * 80)

mapped_files = list(MAPPED_DIR.glob("*_mapped_expression.csv"))
print(f"\nFound {len(mapped_files)} mapped files")

# Load all mapped data
mapped_data = {}
for f in mapped_files:
    gse_id = f.stem.replace("_mapped_expression", "")
    df = pd.read_csv(f, index_col=0)
    mapped_data[gse_id] = df
    print(f"  {gse_id}: {df.shape[0]} genes, {df.shape[1]} samples")

# ============================================================
# 2. Load labels
# ============================================================

print("\n" + "=" * 80)
print("STEP 2: LOAD SAMPLE LABELS")
print("=" * 80)

labels_df = pd.read_csv(LABELS_FILE)
print(f"Loaded {len(labels_df)} samples")

# ============================================================
# 3. Differential Expression with Mapped Genes
# ============================================================

print("\n" + "=" * 80)
print("STEP 3: DIFFERENTIAL EXPRESSION WITH MAPPED GENES")
print("=" * 80)


def perform_de_analysis(expression_df, sample_labels):
    """Perform differential expression using mapped genes"""
    # Clean sample IDs
    expression_df.columns = (
        expression_df.columns.str.replace('"', "").str.replace("'", "").str.strip()
    )
    sample_labels["sample_id"] = (
        sample_labels["sample_id"]
        .astype(str)
        .str.replace('"', "")
        .str.replace("'", "")
        .str.strip()
    )

    # Get Alzheimer and Control samples
    alzheimer_samples = sample_labels[sample_labels["condition"] == "Alzheimer"][
        "sample_id"
    ].tolist()
    control_samples = sample_labels[sample_labels["condition"] == "Control"][
        "sample_id"
    ].tolist()

    # Find available samples
    alzheimer_available = [s for s in alzheimer_samples if s in expression_df.columns]
    control_available = [s for s in control_samples if s in expression_df.columns]

    if len(alzheimer_available) < 2 or len(control_available) < 2:
        return None

    # Subset expression
    available_samples = alzheimer_available + control_available
    expr_subset = expression_df[available_samples]

    # Perform t-test for each gene
    results = []
    for gene in expr_subset.index:
        alzheimer_expr = expr_subset.loc[gene, alzheimer_available].dropna().values
        control_expr = expr_subset.loc[gene, control_available].dropna().values

        if len(alzheimer_expr) > 1 and len(control_expr) > 1:
            mean_alzheimer = np.mean(alzheimer_expr)
            mean_control = np.mean(control_expr)
            log2fc = np.log2((mean_alzheimer + 0.001) / (mean_control + 0.001))
            t_stat, p_value = stats.ttest_ind(
                alzheimer_expr, control_expr, equal_var=False
            )

            results.append(
                {
                    "Gene": gene,
                    "logFC": log2fc,
                    "p_value": p_value,
                    "mean_Alzheimer": mean_alzheimer,
                    "mean_Control": mean_control,
                }
            )

    results_df = pd.DataFrame(results)
    if len(results_df) > 0:
        results_df["adj_p_value"] = multipletests(
            results_df["p_value"], method="fdr_bh"
        )[1]
        results_df["direction"] = "NS"
        results_df.loc[
            (results_df["logFC"] > 0.5) & (results_df["adj_p_value"] < 0.05),
            "direction",
        ] = "Up"
        results_df.loc[
            (results_df["logFC"] < -0.5) & (results_df["adj_p_value"] < 0.05),
            "direction",
        ] = "Down"
        results_df = results_df.sort_values("adj_p_value")

    return results_df


# Perform DE for each mapped dataset
de_results = {}
for gse_id, expr_df in mapped_data.items():
    if gse_id == "GSE6834" or gse_id == "GSE15222" or gse_id == "GSE37263":
        continue  # Skip datasets that didn't map

    print(f"\nProcessing {gse_id}...")
    sample_labels = labels_df[labels_df["gse_id"] == gse_id]

    if len(sample_labels) == 0:
        print(f"  No labels for {gse_id}")
        continue

    results = perform_de_analysis(expr_df, sample_labels)

    if results is not None and len(results) > 0:
        de_results[gse_id] = results
        n_sig = len(results[results["adj_p_value"] < 0.05])
        n_up = len(results[(results["adj_p_value"] < 0.05) & (results["logFC"] > 0.5)])
        n_down = len(
            results[(results["adj_p_value"] < 0.05) & (results["logFC"] < -0.5)]
        )
        print(f"  Significant: {n_sig} (Up: {n_up}, Down: {n_down})")

# ============================================================
# 4. Identify top genes across datasets
# ============================================================

print("\n" + "=" * 80)
print("STEP 4: IDENTIFY TOP GENES ACROSS DATASETS")
print("=" * 80)

# Collect significant genes from each dataset
all_sig_genes = []
for gse_id, results in de_results.items():
    sig_genes = results[results["adj_p_value"] < 0.05]["Gene"].tolist()
    all_sig_genes.extend(sig_genes)
    print(f"  {gse_id}: {len(sig_genes)} significant genes")

# Count gene frequency
gene_counts = Counter(all_sig_genes)
print(f"\nTotal unique significant genes: {len(gene_counts)}")

# Get top genes (present in multiple datasets)
top_genes = [gene for gene, count in gene_counts.most_common(100)]
print(f"Top 100 genes across datasets: {len(top_genes)}")

# ============================================================
# 5. Prepare ML data
# ============================================================

print("\n" + "=" * 80)
print("STEP 5: PREPARE ML DATA")
print("=" * 80)

# Create combined feature matrix with mapped genes
all_samples = []
all_labels = []
all_datasets = []

for gse_id, expr_df in mapped_data.items():
    if gse_id not in de_results:
        continue

    # Get labels for this dataset
    sample_labels = labels_df[labels_df["gse_id"] == gse_id]

    # Get available genes
    available_genes = [g for g in top_genes if g in expr_df.index]

    if len(available_genes) == 0:
        continue

    # Subset expression
    expr_subset = expr_df.loc[available_genes].T

    # Add labels
    for sample_id in expr_subset.index:
        sample_id_clean = str(sample_id).replace('"', "").replace("'", "").strip()
        label_row = sample_labels[
            sample_labels["sample_id"]
            .astype(str)
            .str.replace('"', "")
            .str.replace("'", "")
            .str.strip()
            == sample_id_clean
        ]

        if len(label_row) > 0:
            all_samples.append(expr_subset.loc[sample_id].values)
            all_labels.append(label_row.iloc[0]["label"])
            all_datasets.append(gse_id)

# Convert to arrays
X = np.array(all_samples)
y = np.array(all_labels)

print(f"Total samples: {len(X)}")
print(f"Features (genes): {X.shape[1]}")
print(f"Alzheimer: {sum(y==1)}")
print(f"Control: {sum(y==0)}")

# Scale
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

# Split
X_train, X_test, y_train, y_test = train_test_split(
    X_scaled, y, test_size=0.2, random_state=42, stratify=y
)

# ============================================================
# 6. Machine Learning
# ============================================================

print("\n" + "=" * 80)
print("STEP 6: MACHINE LEARNING")
print("=" * 80)

models = {
    "Random Forest": RandomForestClassifier(
        n_estimators=100, random_state=42, n_jobs=-1
    ),
    "Gradient Boosting": GradientBoostingClassifier(n_estimators=100, random_state=42),
    "Extra Trees": ExtraTreesClassifier(n_estimators=100, random_state=42, n_jobs=-1),
    "AdaBoost": AdaBoostClassifier(n_estimators=100, random_state=42),
    "Logistic Regression": LogisticRegression(max_iter=1000, random_state=42),
    "SVM (RBF)": SVC(kernel="rbf", random_state=42, probability=True),
    "KNN": KNeighborsClassifier(n_neighbors=5),
    "Decision Tree": DecisionTreeClassifier(random_state=42),
}

results = []
feature_importance_dict = {}

for name, model in models.items():
    print(f"\nTraining {name}...")
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    cv_scores = cross_val_score(model, X_train, y_train, cv=cv, scoring="accuracy")

    model.fit(X_train, y_train)
    y_pred = model.predict(X_test)
    y_prob = (
        model.predict_proba(X_test)[:, 1] if hasattr(model, "predict_proba") else None
    )

    accuracy = accuracy_score(y_test, y_pred)
    f1 = f1_score(y_test, y_pred)
    auc = roc_auc_score(y_test, y_prob) if y_prob is not None else 0

    results.append(
        {
            "Model": name,
            "CV_Accuracy": np.mean(cv_scores),
            "Test_Accuracy": accuracy,
            "F1_Score": f1,
            "AUC": auc,
        }
    )

    if hasattr(model, "feature_importances_"):
        feature_importance_dict[name] = model.feature_importances_
    elif hasattr(model, "coef_"):
        feature_importance_dict[name] = np.abs(model.coef_).flatten()

    print(f"  CV Accuracy: {np.mean(cv_scores):.3f}")
    print(f"  Test Accuracy: {accuracy:.3f}")
    print(f"  AUC: {auc:.3f}")

# ============================================================
# 7. Borda Count for Top Genes
# ============================================================

print("\n" + "=" * 80)
print("STEP 7: BORDA COUNT FOR TOP GENES")
print("=" * 80)

# Get feature names (gene symbols)
feature_names = top_genes[: X.shape[1]]

# Combine importance from models
ensemble_importance = np.zeros(len(feature_names))
total_weight = 0

for name, importance in feature_importance_dict.items():
    if len(importance) == len(feature_names):
        weight = (
            results[[r["Model"] == name for r in results]][0]["AUC"]
            if any([r["Model"] == name for r in results])
            else 0.5
        )
        ensemble_importance += weight * importance
        total_weight += weight

if total_weight > 0:
    ensemble_importance /= total_weight

# Create feature importance dataframe
feature_importance_df = pd.DataFrame(
    {"Gene": feature_names, "Importance": ensemble_importance}
).sort_values("Importance", ascending=False)

# Top 10 genes
top10_genes = feature_importance_df.head(10)

print("\n" + "=" * 80)
print("TOP 10 GENES FOR DEMENTIA (WITH GENE SYMBOLS)")
print("=" * 80)

for i, (idx, row) in enumerate(top10_genes.iterrows(), 1):
    print(f"{i:2d}. {row['Gene']:15s} (Importance: {row['Importance']:.4f})")

# ============================================================
# 8. Save results
# ============================================================

print("\n" + "=" * 80)
print("STEP 8: SAVING RESULTS")
print("=" * 80)

# Save top genes
top10_genes.to_csv(OUTPUT_DIR / "top10_genes_final.csv", index=False)

# Save all feature importance
feature_importance_df.to_csv(OUTPUT_DIR / "gene_importance.csv", index=False)

# Save model results
results_df = pd.DataFrame(results)
results_df.to_csv(OUTPUT_DIR / "model_performance.csv", index=False)

# Save DE results
for gse_id, results in de_results.items():
    results.to_csv(OUTPUT_DIR / f"{gse_id}_DE_results.csv", index=False)

# Create final report
report_file = OUTPUT_DIR / "final_report.txt"
with open(report_file, "w", encoding="utf-8") as f:
    f.write("=" * 80 + "\n")
    f.write("FINAL REPORT: TOP GENES FOR DEMENTIA\n")
    f.write("=" * 80 + "\n\n")

    f.write(f"Analysis Date: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Datasets Analyzed: {len(de_results)}\n")
    f.write(f"Total Samples: {len(X)}\n")
    f.write(f"Features (Genes): {len(feature_names)}\n\n")

    f.write("=" * 80 + "\n")
    f.write("TOP 10 GENES FOR DEMENTIA\n")
    f.write("=" * 80 + "\n\n")

    for i, (idx, row) in enumerate(top10_genes.iterrows(), 1):
        f.write(f"{i:2d}. {row['Gene']}\n")
        f.write(f"    Importance Score: {row['Importance']:.4f}\n")

        # Add biological context
        known_genes = {
            "FIS1": "Mitochondrial fission - Mitochondrial dynamics",
            "PDXP": "Vitamin B6 metabolism - Neurotransmitter synthesis",
            "IFNA17": "Interferon - Neuroinflammation",
            "PGAM1": "Glycolysis - Energy metabolism",
            "ZNF398": "Transcription regulation - Zinc finger protein",
        }
        if row["Gene"] in known_genes:
            f.write(f"    Function: {known_genes[row['Gene']]}\n")
        f.write("\n")

    f.write("=" * 80 + "\n")
    f.write("MODEL PERFORMANCE\n")
    f.write("=" * 80 + "\n\n")
    f.write(
        results_df[["Model", "CV_Accuracy", "Test_Accuracy", "AUC"]].to_string(
            index=False
        )
    )

print(f"[OK] Report saved: {report_file}")

print("\n" + "=" * 80)
print("ANALYSIS COMPLETE!")
print("=" * 80)
print(f"\nOutput saved to: {OUTPUT_DIR}")
print("\nKey files:")
print(f"  - Top 10 genes: top10_genes_final.csv")
print(f"  - Gene importance: gene_importance.csv")
print(f"  - Model performance: model_performance.csv")
print(f"  - Final report: final_report.txt")
print("=" * 80)
