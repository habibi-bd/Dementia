# """
# STEP 9: MACHINE LEARNING CLASSIFICATION (FIXED)
# Now with proper feature handling
# """

# import pandas as pd
# import numpy as np
# from sklearn.model_selection import train_test_split, cross_val_score, StratifiedKFold
# from sklearn.preprocessing import StandardScaler
# from sklearn.ensemble import (
#     RandomForestClassifier,
#     GradientBoostingClassifier,
#     AdaBoostClassifier,
#     ExtraTreesClassifier,
# )
# from sklearn.linear_model import LogisticRegression
# from sklearn.svm import SVC
# from sklearn.neighbors import KNeighborsClassifier
# from sklearn.tree import DecisionTreeClassifier
# from sklearn.metrics import (
#     accuracy_score,
#     f1_score,
#     roc_auc_score,
#     confusion_matrix,
#     classification_report,
# )
# import matplotlib.pyplot as plt
# import seaborn as sns
# from pathlib import Path
# import warnings

# warnings.filterwarnings("ignore")

# BASE = Path(r"D:\Alzheimer")
# ML_DATA_DIR = BASE / "outputs" / "08_ml_data"
# OUTPUT_DIR = BASE / "outputs" / "09_ml_results"
# OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# print("=" * 80)
# print("STEP 9: MACHINE LEARNING CLASSIFICATION (FIXED)")
# print("=" * 80)

# # Load combined data
# combined_file = ML_DATA_DIR / "combined_ml_data.csv"
# if not combined_file.exists():
#     print(
#         "\n[ERROR] Combined data not found. Please run step08_prepare_ml_data.py first."
#     )
#     exit(1)

# data = pd.read_csv(combined_file, index_col=0)
# print(f"\nLoaded data: {len(data)} samples")

# # Identify feature columns (all except 'label' and 'dataset')
# feature_cols = [col for col in data.columns if col not in ["label", "dataset"]]
# print(f"Number of features (genes): {len(feature_cols)}")

# # Check if we have features
# if len(feature_cols) == 0:
#     print("\n[ERROR] No features found! Check your data preparation.")
#     exit(1)

# # Prepare features and labels
# X = data[feature_cols].values
# y = data["label"].values
# datasets = data["dataset"].values if "dataset" in data.columns else None

# print(f"\nSample distribution:")
# print(f"  Alzheimer: {sum(y==1)}")
# print(f"  Control: {sum(y==0)}")

# # Scale features
# scaler = StandardScaler()
# X_scaled = scaler.fit_transform(X)

# # Split data
# X_train, X_test, y_train, y_test = train_test_split(
#     X_scaled, y, test_size=0.2, random_state=42, stratify=y
# )

# print(f"\nTraining samples: {len(X_train)}")
# print(f"Test samples: {len(X_test)}")

# # Define models - add more powerful models
# models = {
#     "Random Forest (100)": RandomForestClassifier(
#         n_estimators=100, random_state=42, n_jobs=-1
#     ),
#     "Random Forest (500)": RandomForestClassifier(
#         n_estimators=500, random_state=42, n_jobs=-1
#     ),
#     "Gradient Boosting": GradientBoostingClassifier(
#         n_estimators=100, learning_rate=0.1, random_state=42
#     ),
#     "Extra Trees": ExtraTreesClassifier(n_estimators=100, random_state=42, n_jobs=-1),
#     "AdaBoost": AdaBoostClassifier(n_estimators=100, random_state=42),
#     "Logistic Regression": LogisticRegression(
#         max_iter=1000, random_state=42, class_weight="balanced"
#     ),
#     "SVM (RBF)": SVC(
#         kernel="rbf", random_state=42, probability=True, class_weight="balanced"
#     ),
#     "SVM (Linear)": SVC(
#         kernel="linear", random_state=42, probability=True, class_weight="balanced"
#     ),
#     "KNN (k=5)": KNeighborsClassifier(n_neighbors=5),
#     "KNN (k=10)": KNeighborsClassifier(n_neighbors=10),
#     "Decision Tree": DecisionTreeClassifier(random_state=42, max_depth=10),
# }

# # Train and evaluate models
# print("\n" + "=" * 80)
# print("TRAINING AND EVALUATING MODELS")
# print("=" * 80)

# results = []
# feature_importance_dict = {}

# for name, model in models.items():
#     print(f"\nTraining {name}...")

#     # Cross-validation
#     cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
#     cv_scores = cross_val_score(model, X_train, y_train, cv=cv, scoring="accuracy")

#     # Train on full training set
#     model.fit(X_train, y_train)

#     # Predict on test set
#     y_pred = model.predict(X_test)
#     y_prob = (
#         model.predict_proba(X_test)[:, 1] if hasattr(model, "predict_proba") else None
#     )

#     # Calculate metrics
#     accuracy = accuracy_score(y_test, y_pred)
#     f1 = f1_score(y_test, y_pred)
#     auc = roc_auc_score(y_test, y_prob) if y_prob is not None else 0

#     # Store results
#     results.append(
#         {
#             "Model": name,
#             "CV_Accuracy": np.mean(cv_scores),
#             "CV_Std": np.std(cv_scores),
#             "Test_Accuracy": accuracy,
#             "F1_Score": f1,
#             "AUC": auc,
#         }
#     )

#     # Get feature importance if available
#     if hasattr(model, "feature_importances_"):
#         feature_importance_dict[name] = model.feature_importances_
#     elif hasattr(model, "coef_"):
#         feature_importance_dict[name] = np.abs(model.coef_).flatten()

#     print(f"  CV Accuracy: {np.mean(cv_scores):.4f} (+/- {np.std(cv_scores):.4f})")
#     print(f"  Test Accuracy: {accuracy:.4f}")
#     print(f"  F1 Score: {f1:.4f}")
#     print(f"  AUC: {auc:.4f}")

# # Create results dataframe
# results_df = pd.DataFrame(results)
# results_df = results_df.sort_values("Test_Accuracy", ascending=False)

# print("\n" + "=" * 80)
# print("MODEL PERFORMANCE SUMMARY")
# print("=" * 80)
# print(
#     results_df[["Model", "CV_Accuracy", "Test_Accuracy", "F1_Score", "AUC"]].to_string(
#         index=False
#     )
# )

# # Save results
# results_df.to_csv(OUTPUT_DIR / "model_performance.csv", index=False)

# # Feature importance analysis
# print("\n" + "=" * 80)
# print("FEATURE IMPORTANCE ANALYSIS")
# print("=" * 80)

# # Get feature names
# feature_names = feature_cols

# # Combine importance from models
# feature_importance_df = None

# for name, importance in feature_importance_dict.items():
#     if len(importance) == len(feature_names):
#         temp_df = pd.DataFrame(
#             {"Feature": feature_names, "Importance": importance, "Model": name}
#         )
#         if feature_importance_df is None:
#             feature_importance_df = temp_df
#         else:
#             feature_importance_df = pd.concat(
#                 [feature_importance_df, temp_df], ignore_index=True
#             )

# if feature_importance_df is not None:
#     # Average importance across models
#     avg_importance = (
#         feature_importance_df.groupby("Feature")["Importance"]
#         .mean()
#         .sort_values(ascending=False)
#     )
#     top_features = pd.DataFrame(
#         {"Feature": avg_importance.index, "Importance": avg_importance.values}
#     ).head(20)

#     top_features.to_csv(OUTPUT_DIR / "top_features.csv", index=False)

#     print("\nTop 20 features (genes):")
#     print(top_features[["Feature", "Importance"]].to_string(index=False))
# else:
#     print("[WARN] No feature importance available")

# # Create visualizations
# print("\n" + "=" * 80)
# print("CREATING VISUALIZATIONS")
# print("=" * 80)

# fig, axes = plt.subplots(2, 2, figsize=(16, 12))

# # Plot 1: Model performance
# ax1 = axes[0, 0]
# top_models = results_df.head(10)
# metrics = top_models.melt(
#     id_vars=["Model"],
#     value_vars=["Test_Accuracy", "F1_Score", "AUC"],
#     var_name="Metric",
#     value_name="Score",
# )
# sns.barplot(data=metrics, x="Model", y="Score", hue="Metric", ax=ax1)
# ax1.set_title("Model Performance Comparison")
# ax1.tick_params(axis="x", rotation=45)
# ax1.legend(loc="lower right")

# # Plot 2: Top features
# ax2 = axes[0, 1]
# if "top_features" in locals() and len(top_features) > 0:
#     top10 = top_features.head(10)
#     ax2.barh(top10["Feature"], top10["Importance"], color="steelblue")
#     ax2.set_title("Top 10 Genes for Classification")
#     ax2.set_xlabel("Importance")

# # Plot 3: CV vs Test accuracy
# ax3 = axes[1, 0]
# ax3.scatter(results_df["CV_Accuracy"], results_df["Test_Accuracy"], s=100, alpha=0.6)
# for _, row in results_df.iterrows():
#     ax3.annotate(
#         row["Model"][:15], (row["CV_Accuracy"], row["Test_Accuracy"]), fontsize=8
#     )
# ax3.plot([0, 1], [0, 1], "--", alpha=0.5)
# ax3.set_xlabel("Cross-Validation Accuracy")
# ax3.set_ylabel("Test Accuracy")
# ax3.set_title("CV vs Test Accuracy")
# ax3.set_xlim(0.4, 1.0)
# ax3.set_ylim(0.4, 1.0)

# # Plot 4: Confusion matrix for best model
# ax4 = axes[1, 1]
# best_model_name = results_df.iloc[0]["Model"]
# best_model = models[best_model_name]
# best_model.fit(X_train, y_train)
# y_pred_best = best_model.predict(X_test)
# cm = confusion_matrix(y_test, y_pred_best)
# sns.heatmap(
#     cm,
#     annot=True,
#     fmt="d",
#     cmap="Blues",
#     ax=ax4,
#     xticklabels=["Control", "Alzheimer"],
#     yticklabels=["Control", "Alzheimer"],
# )
# ax4.set_title(f"Confusion Matrix - {best_model_name[:20]}")
# ax4.set_xlabel("Predicted")
# ax4.set_ylabel("Actual")

# plt.tight_layout()
# plt.savefig(OUTPUT_DIR / "ml_results.png", dpi=300)
# plt.close()
# print("[OK] Visualization saved")

# print("\n" + "=" * 80)
# print("STEP 9 COMPLETE!")
# print("=" * 80)
# print(f"\nOutput saved to: {OUTPUT_DIR}")


# """
# STEP 8: PREPARE DATA FOR MACHINE LEARNING (FIXED - Handles numeric columns)
# Create feature matrices for ML classification - CORRECT TRANSPOSITION
# """

# import pandas as pd
# import numpy as np
# from pathlib import Path
# from collections import Counter

# BASE = Path(r"D:\Alzheimer")
# DE_DIR = BASE / "outputs" / "06_differential_expression"
# PARSED_DIR = BASE / "outputs" / "03_parsed_matrices"
# LABELS_FILE = BASE / "data" / "labels.csv"
# OUTPUT_DIR = BASE / "outputs" / "08_ml_data"
# OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# print("=" * 80)
# print("STEP 8: PREPARE DATA FOR MACHINE LEARNING (FIXED)")
# print("=" * 80)

# # Load labels
# labels_df = pd.read_csv(LABELS_FILE)
# print(f"\nLoaded labels: {len(labels_df)} samples")

# # Get datasets with good DE results
# GOOD_DATASETS = [
#     "GSE33000",  # 29,902 significant genes
#     "GSE44770",  # 26,507 significant genes
#     "GSE5281",  # 15,739 significant genes
#     "GSE15222",  # 10,738 significant genes
#     "GSE36980",  # 4,642 significant genes
# ]

# print(f"\nUsing {len(GOOD_DATASETS)} datasets for ML analysis")

# # First, identify the top genes from all datasets
# print("\nIdentifying top genes across datasets...")
# all_sig_genes = []

# for gse_id in GOOD_DATASETS:
#     de_file = DE_DIR / f"{gse_id}_DE_results.csv"
#     if de_file.exists():
#         df = pd.read_csv(de_file)
#         # Get significant genes with |logFC| > 0.5
#         sig_genes = df[(df["adj_p_value"] < 0.05) & (np.abs(df["logFC"]) > 0.5)]
#         sig_genes = sig_genes.sort_values(
#             "logFC", key=lambda x: x.abs(), ascending=False
#         )
#         all_sig_genes.extend(sig_genes["Probe"].tolist())
#         print(f"  {gse_id}: {len(sig_genes)} significant genes")

# # Get top 100 genes across all datasets
# gene_counts = Counter(all_sig_genes)
# top_genes = [gene for gene, count in gene_counts.most_common(100)]
# print(f"\nSelected {len(top_genes)} top genes for ML")

# # Create feature matrices
# print("\nCreating feature matrices...")
# all_features = {}

# for gse_id in GOOD_DATASETS:
#     print(f"\nProcessing {gse_id}...")

#     # Load expression data
#     expr_file = PARSED_DIR / f"{gse_id}_expression.csv"
#     if not expr_file.exists():
#         print(f"  [WARN] Expression file not found")
#         continue

#     expr_df = pd.read_csv(expr_file, index_col=0)

#     # Get labels for this dataset
#     gse_labels = labels_df[labels_df["gse_id"] == gse_id]
#     if len(gse_labels) == 0:
#         print(f"  [WARN] No labels found for {gse_id}")
#         continue

#     # Filter to available probes
#     available_probes = [p for p in top_genes if p in expr_df.index]
#     if len(available_probes) == 0:
#         print(f"  [WARN] No top probes found in {gse_id}")
#         continue

#     print(f"  Found {len(available_probes)} top genes in this dataset")

#     # Subset expression data - KEEP AS GENES x SAMPLES
#     expr_subset = expr_df.loc[available_probes]

#     # Transpose: samples as rows, genes as columns
#     feature_matrix = expr_subset.T

#     # Add labels (match sample IDs)
#     # Convert sample IDs to string for matching
#     feature_matrix["label"] = feature_matrix.index.map(
#         lambda x: (
#             gse_labels[gse_labels["sample_id"].astype(str) == str(x)]["label"].values[0]
#             if str(x) in gse_labels["sample_id"].astype(str).values
#             else np.nan
#         )
#     )

#     # Remove samples without labels
#     feature_matrix = feature_matrix.dropna(subset=["label"])

#     # Clean column names - handle both string and numeric columns
#     new_columns = []
#     for col in feature_matrix.columns:
#         if col in ["label"]:
#             new_columns.append(col)
#         else:
#             # Convert to string and clean
#             col_str = str(col)
#             col_str = col_str.replace('"', "").replace("'", "").strip()
#             new_columns.append(col_str)

#     feature_matrix.columns = new_columns

#     print(f"  Samples: {len(feature_matrix)}")
#     print(f"  Features (genes): {len(available_probes)}")
#     print(f"  Alzheimer: {sum(feature_matrix['label'] == 1)}")
#     print(f"  Control: {sum(feature_matrix['label'] == 0)}")

#     if len(feature_matrix) > 0:
#         # Save
#         output_file = OUTPUT_DIR / f"{gse_id}_ml_data.csv"
#         feature_matrix.to_csv(output_file)
#         print(f"  [OK] Saved to {output_file}")
#         all_features[gse_id] = feature_matrix

# # Create combined dataset
# print("\n" + "=" * 80)
# print("Creating combined dataset...")
# print("=" * 80)

# combined_data = pd.DataFrame()
# for gse_id, df in all_features.items():
#     df_copy = df.copy()
#     df_copy["dataset"] = gse_id
#     combined_data = pd.concat([combined_data, df_copy], ignore_index=False)

# # Fill NaN with 0
# combined_data = combined_data.fillna(0)

# # Save combined data
# combined_file = OUTPUT_DIR / "combined_ml_data.csv"
# combined_data.to_csv(combined_file)
# print(f"[OK] Combined data saved: {combined_file}")
# print(f"  Total samples: {len(combined_data)}")
# print(
#     f"  Total features (genes): {len(combined_data.columns) - 2}"
# )  # -2 for label and dataset

# # Feature statistics
# feature_cols = [col for col in combined_data.columns if col not in ["label", "dataset"]]
# print(f"\nFeature statistics:")
# print(f"  Number of features: {len(feature_cols)}")
# print(f"  Samples: {len(combined_data)}")
# print(f"  Alzheimer: {sum(combined_data['label'] == 1)}")
# print(f"  Control: {sum(combined_data['label'] == 0)}")

# # Print first few feature names as sample
# print(f"\nSample features (first 5): {feature_cols[:5]}")

# print("\n" + "=" * 80)
# print("STEP 8 COMPLETE!")
# print("=" * 80)
# print("\nNext step: python src/step09_machine_learning.py")


"""
STEP 9: MACHINE LEARNING CLASSIFICATION (COMPLETE)
Train multiple ML models and generate comprehensive report
"""

import pandas as pd
import numpy as np
from sklearn.model_selection import train_test_split, cross_val_score, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import (
    RandomForestClassifier,
    GradientBoostingClassifier,
    AdaBoostClassifier,
    ExtraTreesClassifier,
)
from sklearn.linear_model import LogisticRegression
from sklearn.svm import SVC
from sklearn.neighbors import KNeighborsClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.metrics import (
    accuracy_score,
    f1_score,
    roc_auc_score,
    confusion_matrix,
    classification_report,
)
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path
import warnings

warnings.filterwarnings("ignore")

BASE = Path(r"D:\Alzheimer")
ML_DATA_DIR = BASE / "outputs" / "08_ml_data"
OUTPUT_DIR = BASE / "outputs" / "09_ml_results"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 9: MACHINE LEARNING CLASSIFICATION")
print("=" * 80)

# Load combined data
combined_file = ML_DATA_DIR / "combined_ml_data.csv"
if not combined_file.exists():
    print(
        "\n[ERROR] Combined data not found. Please run step08_prepare_ml_data.py first."
    )
    exit(1)

data = pd.read_csv(combined_file, index_col=0)
print(f"\nLoaded data: {len(data)} samples")

# Identify feature columns (all except 'label' and 'dataset')
feature_cols = [col for col in data.columns if col not in ["label", "dataset"]]
print(f"Number of features (genes): {len(feature_cols)}")

# Check if we have features
if len(feature_cols) == 0:
    print("\n[ERROR] No features found! Check your data preparation.")
    exit(1)

# Prepare features and labels
X = data[feature_cols].values
y = data["label"].values
datasets = data["dataset"].values if "dataset" in data.columns else None

print(f"\nSample distribution:")
print(f"  Alzheimer: {sum(y==1)}")
print(f"  Control: {sum(y==0)}")

# Scale features
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

# Split data
X_train, X_test, y_train, y_test = train_test_split(
    X_scaled, y, test_size=0.2, random_state=42, stratify=y
)

print(f"\nTraining samples: {len(X_train)}")
print(f"Test samples: {len(X_test)}")

# Define models
models = {
    "Random Forest": RandomForestClassifier(
        n_estimators=100, random_state=42, n_jobs=-1
    ),
    "Gradient Boosting": GradientBoostingClassifier(
        n_estimators=100, learning_rate=0.1, random_state=42
    ),
    "Extra Trees": ExtraTreesClassifier(n_estimators=100, random_state=42, n_jobs=-1),
    "AdaBoost": AdaBoostClassifier(n_estimators=100, random_state=42),
    "Logistic Regression": LogisticRegression(
        max_iter=1000, random_state=42, class_weight="balanced"
    ),
    "SVM (RBF)": SVC(
        kernel="rbf", random_state=42, probability=True, class_weight="balanced"
    ),
    "KNN": KNeighborsClassifier(n_neighbors=5),
    "Decision Tree": DecisionTreeClassifier(random_state=42, max_depth=10),
}

# Train and evaluate models
print("\n" + "=" * 80)
print("TRAINING AND EVALUATING MODELS")
print("=" * 80)

results = []
feature_importance_dict = {}

for name, model in models.items():
    print(f"\nTraining {name}...")

    # Cross-validation
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    cv_scores = cross_val_score(model, X_train, y_train, cv=cv, scoring="accuracy")

    # Train on full training set
    model.fit(X_train, y_train)

    # Predict on test set
    y_pred = model.predict(X_test)
    y_prob = (
        model.predict_proba(X_test)[:, 1] if hasattr(model, "predict_proba") else None
    )

    # Calculate metrics
    accuracy = accuracy_score(y_test, y_pred)
    f1 = f1_score(y_test, y_pred)
    auc = roc_auc_score(y_test, y_prob) if y_prob is not None else 0

    # Store results
    results.append(
        {
            "Model": name,
            "CV_Accuracy": np.mean(cv_scores),
            "CV_Std": np.std(cv_scores),
            "Test_Accuracy": accuracy,
            "F1_Score": f1,
            "AUC": auc,
        }
    )

    # Get feature importance if available
    if hasattr(model, "feature_importances_"):
        feature_importance_dict[name] = model.feature_importances_
    elif hasattr(model, "coef_"):
        feature_importance_dict[name] = np.abs(model.coef_).flatten()

    print(f"  CV Accuracy: {np.mean(cv_scores):.4f} (+/- {np.std(cv_scores):.4f})")
    print(f"  Test Accuracy: {accuracy:.4f}")
    print(f"  F1 Score: {f1:.4f}")
    print(f"  AUC: {auc:.4f}")

# Create results dataframe
results_df = pd.DataFrame(results)
results_df = results_df.sort_values("Test_Accuracy", ascending=False)

print("\n" + "=" * 80)
print("MODEL PERFORMANCE SUMMARY")
print("=" * 80)
print(
    results_df[["Model", "CV_Accuracy", "Test_Accuracy", "F1_Score", "AUC"]].to_string(
        index=False
    )
)

# Save results
results_df.to_csv(OUTPUT_DIR / "model_performance.csv", index=False)

# Feature importance analysis
print("\n" + "=" * 80)
print("FEATURE IMPORTANCE ANALYSIS")
print("=" * 80)

# Get feature names
feature_names = feature_cols

# Combine importance from models
feature_importance_df = None

for name, importance in feature_importance_dict.items():
    if len(importance) == len(feature_names):
        temp_df = pd.DataFrame(
            {"Feature": feature_names, "Importance": importance, "Model": name}
        )
        if feature_importance_df is None:
            feature_importance_df = temp_df
        else:
            feature_importance_df = pd.concat(
                [feature_importance_df, temp_df], ignore_index=True
            )

if feature_importance_df is not None:
    # Average importance across models
    avg_importance = (
        feature_importance_df.groupby("Feature")["Importance"]
        .mean()
        .sort_values(ascending=False)
    )
    top_features = pd.DataFrame(
        {"Feature": avg_importance.index, "Importance": avg_importance.values}
    ).head(20)

    top_features.to_csv(OUTPUT_DIR / "top_features.csv", index=False)

    print("\nTop 20 features (genes):")
    print(top_features[["Feature", "Importance"]].to_string(index=False))
else:
    print("[WARN] No feature importance available")
    top_features = pd.DataFrame({"Feature": [], "Importance": []})

# Create visualizations
print("\n" + "=" * 80)
print("CREATING VISUALIZATIONS")
print("=" * 80)

fig, axes = plt.subplots(2, 2, figsize=(16, 12))

# Plot 1: Model performance
ax1 = axes[0, 0]
metrics = results_df.melt(
    id_vars=["Model"],
    value_vars=["Test_Accuracy", "F1_Score", "AUC"],
    var_name="Metric",
    value_name="Score",
)
sns.barplot(data=metrics, x="Model", y="Score", hue="Metric", ax=ax1)
ax1.set_title("Model Performance Comparison")
ax1.tick_params(axis="x", rotation=45)
ax1.legend(loc="lower right")

# Plot 2: Top features
ax2 = axes[0, 1]
if len(top_features) > 0:
    top10 = top_features.head(10)
    ax2.barh(top10["Feature"], top10["Importance"], color="steelblue")
    ax2.set_title("Top 10 Genes for Classification")
    ax2.set_xlabel("Importance")

# Plot 3: CV vs Test accuracy
ax3 = axes[1, 0]
ax3.scatter(results_df["CV_Accuracy"], results_df["Test_Accuracy"], s=100, alpha=0.6)
for _, row in results_df.iterrows():
    ax3.annotate(
        row["Model"][:15], (row["CV_Accuracy"], row["Test_Accuracy"]), fontsize=8
    )
ax3.plot([0, 1], [0, 1], "--", alpha=0.5)
ax3.set_xlabel("Cross-Validation Accuracy")
ax3.set_ylabel("Test Accuracy")
ax3.set_title("CV vs Test Accuracy")
ax3.set_xlim(0.4, 1.0)
ax3.set_ylim(0.4, 1.0)

# Plot 4: Confusion matrix for best model
ax4 = axes[1, 1]
best_model_name = results_df.iloc[0]["Model"]
best_model = models[best_model_name]
best_model.fit(X_train, y_train)
y_pred_best = best_model.predict(X_test)
cm = confusion_matrix(y_test, y_pred_best)
sns.heatmap(
    cm,
    annot=True,
    fmt="d",
    cmap="Blues",
    ax=ax4,
    xticklabels=["Control", "Alzheimer"],
    yticklabels=["Control", "Alzheimer"],
)
ax4.set_title(f"Confusion Matrix - {best_model_name[:20]}")
ax4.set_xlabel("Predicted")
ax4.set_ylabel("Actual")

plt.tight_layout()
plt.savefig(OUTPUT_DIR / "ml_results.png", dpi=300)
plt.close()
print("[OK] Visualization saved")

# ============================================================================
# GENERATE COMPREHENSIVE REPORT
# ============================================================================
print("\n" + "=" * 80)
print("GENERATING REPORT")
print("=" * 80)

# Get best model details
best = results_df.iloc[0]
best_model = models[best["Model"]]
best_model.fit(X_train, y_train)
y_pred_best = best_model.predict(X_test)
y_prob_best = (
    best_model.predict_proba(X_test)[:, 1]
    if hasattr(best_model, "predict_proba")
    else None
)

# Get confusion matrix
cm_best = confusion_matrix(y_test, y_pred_best)
tn, fp, fn, tp = cm_best.ravel()

# Calculate additional metrics
sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0
specificity = tn / (tn + fp) if (tn + fp) > 0 else 0
precision = tp / (tp + fp) if (tp + fp) > 0 else 0

# Create report
report_file = OUTPUT_DIR / "ml_analysis_report.txt"
with open(report_file, "w", encoding="utf-8") as f:
    f.write("=" * 80 + "\n")
    f.write("MACHINE LEARNING ANALYSIS REPORT\n")
    f.write("=" * 80 + "\n\n")

    f.write(f"Analysis Date: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Total Samples: {len(data)}\n")
    f.write(f"Features: {len(feature_cols)}\n\n")

    f.write("=" * 80 + "\n")
    f.write("MODEL PERFORMANCE\n")
    f.write("=" * 80 + "\n\n")

    # Format the results table
    f.write(
        results_df[
            ["Model", "CV_Accuracy", "Test_Accuracy", "F1_Score", "AUC"]
        ].to_string(index=False)
    )
    f.write("\n\n")

    f.write("=" * 80 + "\n")
    f.write("BEST PERFORMING MODEL\n")
    f.write("=" * 80 + "\n\n")

    f.write(f"Model: {best['Model']}\n")
    f.write(f"CV Accuracy: {best['CV_Accuracy']:.4f}\n")
    f.write(f"Test Accuracy: {best['Test_Accuracy']:.4f}\n")
    f.write(f"F1 Score: {best['F1_Score']:.4f}\n")
    f.write(f"AUC: {best['AUC']:.4f}\n\n")

    f.write("Confusion Matrix:\n")
    f.write(f"  True Positives (Alzheimer): {tp}\n")
    f.write(f"  True Negatives (Control): {tn}\n")
    f.write(f"  False Positives: {fp}\n")
    f.write(f"  False Negatives: {fn}\n\n")

    f.write("Additional Metrics:\n")
    f.write(f"  Sensitivity (Recall): {sensitivity:.4f}\n")
    f.write(f"  Specificity: {specificity:.4f}\n")
    f.write(f"  Precision: {precision:.4f}\n\n")

    f.write("=" * 80 + "\n")
    f.write("TOP 10 GENES FOR CLASSIFICATION\n")
    f.write("=" * 80 + "\n\n")

    if len(top_features) > 0:
        top10 = top_features.head(10)
        for i, (idx, row) in enumerate(top10.iterrows(), 1):
            # Format the feature name
            feature_name = str(row["Feature"])
            # Clean up the feature name for display
            if feature_name.startswith('"') and feature_name.endswith('"'):
                feature_name = feature_name[1:-1]
            f.write(f"{i:2d}. {feature_name}: {row['Importance']:.4f}\n")
    else:
        f.write("No feature importance available.\n")

    f.write("\n" + "=" * 80 + "\n")
    f.write("DATASET INFORMATION\n")
    f.write("=" * 80 + "\n\n")

    # Dataset breakdown
    if datasets is not None:
        dataset_counts = data.groupby("dataset")["label"].agg(["count", "sum"])
        dataset_counts.columns = ["Total_Samples", "Alzheimer"]
        dataset_counts["Control"] = (
            dataset_counts["Total_Samples"] - dataset_counts["Alzheimer"]
        )
        f.write(dataset_counts.to_string())
    else:
        f.write(f"Total Alzheimer samples: {sum(y==1)}\n")
        f.write(f"Total Control samples: {sum(y==0)}\n")

    f.write("\n\n" + "=" * 80 + "\n")
    f.write("RECOMMENDATIONS\n")
    f.write("=" * 80 + "\n\n")

    if best["Test_Accuracy"] > 0.9:
        f.write(
            "[EXCELLENT] The model shows excellent performance with >90% accuracy.\n"
        )
        f.write("These genes can be considered as potential biomarkers for dementia.\n")
    elif best["Test_Accuracy"] > 0.8:
        f.write("[GOOD] The model shows good performance with >80% accuracy.\n")
        f.write("Top genes show promising potential for further validation.\n")
    elif best["Test_Accuracy"] > 0.7:
        f.write("[MODERATE] The model shows moderate performance.\n")
        f.write("Consider feature engineering or collecting more samples.\n")
    else:
        f.write("[NEEDS IMPROVEMENT] The model performance is below 70%.\n")
        f.write("Consider:\n")
        f.write("  1. Adding more features (genes)\n")
        f.write("  2. Collecting more samples\n")
        f.write("  3. Trying different feature selection methods\n")

print(f"[OK] Report saved: {report_file}")

print("\n" + "=" * 80)
print("STEP 9 COMPLETE!")
print("=" * 80)
print(f"\nOutput saved to: {OUTPUT_DIR}")
print("\nGenerated files:")
print(f"  - Model performance: model_performance.csv")
print(f"  - Top features: top_features.csv")
print(f"  - Visualization: ml_results.png")
print(f"  - Full report: ml_analysis_report.txt")
print("=" * 80)
