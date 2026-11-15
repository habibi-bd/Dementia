"""
DEBUG: Check Sample ID Matching
Identify why samples aren't being matched
"""

import pandas as pd
from pathlib import Path

BASE = Path(r"D:\Alzheimer")
DATA = BASE / "data"
PARSED_DIR = BASE / "outputs" / "03_parsed_matrices"
LABELS_DIR = BASE / "outputs" / "05_sample_labels"

print("=" * 80)
print("DEBUG: SAMPLE ID MATCHING")
print("=" * 80)

# 1. Load labels
labels_file = DATA / "labels.csv"
if labels_file.exists():
    labels_df = pd.read_csv(labels_file)
    print(f"\n✅ Labels file loaded: {len(labels_df)} samples")
    print(f"   Columns: {labels_df.columns.tolist()}")
    print(f"\nFirst 10 rows:")
    print(labels_df.head(10))
else:
    print(f"\n❌ Labels file not found: {labels_file}")
    exit(1)

# 2. Check a sample expression file
expr_file = PARSED_DIR / "GSE33000_expression.csv"
if expr_file.exists():
    expr_df = pd.read_csv(expr_file, index_col=0)
    print(
        f"\n✅ Expression file loaded: {expr_df.shape[0]} probes, {expr_df.shape[1]} samples"
    )
    print(f"   Sample IDs (first 10): {expr_df.columns[:10].tolist()}")
else:
    print(f"\n❌ Expression file not found: {expr_file}")
    exit(1)

# 3. Check GSE33000 labels
gse33000_labels = labels_df[labels_df["gse_id"] == "GSE33000"]
print(f"\n📊 GSE33000 labels: {len(gse33000_labels)} samples")
print(f"   Sample IDs: {gse33000_labels['sample_id'].tolist()[:10]}")

# 4. Find matching samples
expr_samples = set(expr_df.columns)
label_samples = set(gse33000_labels["sample_id"].astype(str))

matching = expr_samples & label_samples
print(f"\n🔍 Matching samples: {len(matching)}")
print(f"   Matching sample IDs: {list(matching)[:10]}")

if len(matching) == 0:
    print("\n❌ NO MATCHING SAMPLES FOUND!")
    print("\nPossible issues:")
    print("  1. Sample IDs in labels don't match expression data")
    print(
        "  2. Sample IDs have different format (e.g., 'GSM1423780' vs 'GSM1423780.1')"
    )
    print("  3. Expression file might be transposed")
    print("  4. Labels file might have different GSE IDs")

    # Check if sample IDs are similar but with differences
    print("\n📝 Sample ID comparison:")
    print(f"   Expression sample format: {list(expr_samples)[:3]}")
    print(f"   Label sample format: {list(label_samples)[:3]}")

    # Check if expression samples might be numeric instead of GSM
    if all(s.startswith("GSM") for s in label_samples):
        print("\n   Labels have GSM format ✓")
    if all(s.startswith("GSM") for s in expr_samples):
        print("   Expression has GSM format ✓")
    else:
        print(
            f"   ⚠️  Expression samples don't start with GSM: {list(expr_samples)[:3]}"
        )
else:
    print("\n✅ Found matching samples!")
