"""
STEP 8: PREPARE DATA FOR MACHINE LEARNING (FIXED - Handles numeric columns)
Create feature matrices for ML classification - CORRECT TRANSPOSITION
"""

import pandas as pd
import numpy as np
from pathlib import Path
from collections import Counter

BASE = Path(r"D:\Alzheimer")
DE_DIR = BASE / "outputs" / "06_differential_expression"
PARSED_DIR = BASE / "outputs" / "03_parsed_matrices"
LABELS_FILE = BASE / "data" / "labels.csv"
OUTPUT_DIR = BASE / "outputs" / "08_ml_data"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 8: PREPARE DATA FOR MACHINE LEARNING (FIXED)")
print("=" * 80)

# Load labels
labels_df = pd.read_csv(LABELS_FILE)
print(f"\nLoaded labels: {len(labels_df)} samples")

# Get datasets with good DE results
GOOD_DATASETS = [
    "GSE33000",  # 29,902 significant genes
    "GSE44770",  # 26,507 significant genes
    "GSE5281",  # 15,739 significant genes
    "GSE15222",  # 10,738 significant genes
    "GSE36980",  # 4,642 significant genes
]

print(f"\nUsing {len(GOOD_DATASETS)} datasets for ML analysis")

# First, identify the top genes from all datasets
print("\nIdentifying top genes across datasets...")
all_sig_genes = []

for gse_id in GOOD_DATASETS:
    de_file = DE_DIR / f"{gse_id}_DE_results.csv"
    if de_file.exists():
        df = pd.read_csv(de_file)
        # Get significant genes with |logFC| > 0.5
        sig_genes = df[(df["adj_p_value"] < 0.05) & (np.abs(df["logFC"]) > 0.5)]
        sig_genes = sig_genes.sort_values(
            "logFC", key=lambda x: x.abs(), ascending=False
        )
        all_sig_genes.extend(sig_genes["Probe"].tolist())
        print(f"  {gse_id}: {len(sig_genes)} significant genes")

# Get top 100 genes across all datasets
gene_counts = Counter(all_sig_genes)
top_genes = [gene for gene, count in gene_counts.most_common(100)]
print(f"\nSelected {len(top_genes)} top genes for ML")

# Create feature matrices
print("\nCreating feature matrices...")
all_features = {}

for gse_id in GOOD_DATASETS:
    print(f"\nProcessing {gse_id}...")

    # Load expression data
    expr_file = PARSED_DIR / f"{gse_id}_expression.csv"
    if not expr_file.exists():
        print(f"  [WARN] Expression file not found")
        continue

    expr_df = pd.read_csv(expr_file, index_col=0)

    # Get labels for this dataset
    gse_labels = labels_df[labels_df["gse_id"] == gse_id]
    if len(gse_labels) == 0:
        print(f"  [WARN] No labels found for {gse_id}")
        continue

    # Filter to available probes
    available_probes = [p for p in top_genes if p in expr_df.index]
    if len(available_probes) == 0:
        print(f"  [WARN] No top probes found in {gse_id}")
        continue

    print(f"  Found {len(available_probes)} top genes in this dataset")

    # Subset expression data - KEEP AS GENES x SAMPLES
    expr_subset = expr_df.loc[available_probes]

    # Transpose: samples as rows, genes as columns
    feature_matrix = expr_subset.T

    # Add labels (match sample IDs)
    # Convert sample IDs to string for matching
    feature_matrix["label"] = feature_matrix.index.map(
        lambda x: (
            gse_labels[gse_labels["sample_id"].astype(str) == str(x)]["label"].values[0]
            if str(x) in gse_labels["sample_id"].astype(str).values
            else np.nan
        )
    )

    # Remove samples without labels
    feature_matrix = feature_matrix.dropna(subset=["label"])

    # Clean column names - handle both string and numeric columns
    new_columns = []
    for col in feature_matrix.columns:
        if col in ["label"]:
            new_columns.append(col)
        else:
            # Convert to string and clean
            col_str = str(col)
            col_str = col_str.replace('"', "").replace("'", "").strip()
            new_columns.append(col_str)

    feature_matrix.columns = new_columns

    print(f"  Samples: {len(feature_matrix)}")
    print(f"  Features (genes): {len(available_probes)}")
    print(f"  Alzheimer: {sum(feature_matrix['label'] == 1)}")
    print(f"  Control: {sum(feature_matrix['label'] == 0)}")

    if len(feature_matrix) > 0:
        # Save
        output_file = OUTPUT_DIR / f"{gse_id}_ml_data.csv"
        feature_matrix.to_csv(output_file)
        print(f"  [OK] Saved to {output_file}")
        all_features[gse_id] = feature_matrix

# Create combined dataset
print("\n" + "=" * 80)
print("Creating combined dataset...")
print("=" * 80)

combined_data = pd.DataFrame()
for gse_id, df in all_features.items():
    df_copy = df.copy()
    df_copy["dataset"] = gse_id
    combined_data = pd.concat([combined_data, df_copy], ignore_index=False)

# Fill NaN with 0
combined_data = combined_data.fillna(0)

# Save combined data
combined_file = OUTPUT_DIR / "combined_ml_data.csv"
combined_data.to_csv(combined_file)
print(f"[OK] Combined data saved: {combined_file}")
print(f"  Total samples: {len(combined_data)}")
print(
    f"  Total features (genes): {len(combined_data.columns) - 2}"
)  # -2 for label and dataset

# Feature statistics
feature_cols = [col for col in combined_data.columns if col not in ["label", "dataset"]]
print(f"\nFeature statistics:")
print(f"  Number of features: {len(feature_cols)}")
print(f"  Samples: {len(combined_data)}")
print(f"  Alzheimer: {sum(combined_data['label'] == 1)}")
print(f"  Control: {sum(combined_data['label'] == 0)}")

# Print first few feature names as sample
print(f"\nSample features (first 5): {feature_cols[:5]}")

print("\n" + "=" * 80)
print("STEP 8 COMPLETE!")
print("=" * 80)
print("\nNext step: python src/step09_machine_learning.py")
