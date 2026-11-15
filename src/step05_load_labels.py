"""
STEP 5: LOAD SAMPLE LABELS
Load the manually curated sample labels for each dataset
"""

import pandas as pd
from pathlib import Path

BASE = Path(r"D:\Alzheimer")
DATA = BASE / "data"
OUTPUT_DIR = BASE / "outputs" / "05_sample_labels"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 5: LOAD SAMPLE LABELS")
print("=" * 80)

# First, let's create the labels file from your data
# You should have a CSV file with columns: gse_id, sample_id, condition, label

# Check for labels file in data directory
labels_file = DATA / "labels.csv"

if not labels_file.exists():
    print("\n⚠️  labels.csv not found in data directory")
    print("Creating sample labels file from the data you provided...")

    # Sample data from your message
    sample_data = [
        # GSE33000
        ("GSE33000", "GSM1423780", "Alzheimer", 1),
        ("GSE33000", "GSM1423781", "Alzheimer", 1),
        ("GSE33000", "GSM1423782", "Alzheimer", 1),
        ("GSE33000", "GSM1423783", "Alzheimer", 1),
        ("GSE33000", "GSM1423784", "Alzheimer", 1),
        # GSE16759
        ("GSE16759", "GSM420146", "Alzheimer", 1),
        ("GSE16759", "GSM420147", "Alzheimer", 1),
        ("GSE16759", "GSM420148", "Alzheimer", 1),
        ("GSE16759", "GSM420149", "Control", 0),
        ("GSE16759", "GSM420150", "Control", 0),
        ("GSE16759", "GSM420151", "Control", 0),
        ("GSE16759", "GSM420152", "Control", 0),
        # GSE15222
        ("GSE15222", "GSM388217", "Alzheimer", 1),
    ]

    labels_df = pd.DataFrame(
        sample_data, columns=["gse_id", "sample_id", "condition", "label"]
    )
    labels_df.to_csv(labels_file, index=False)
    print(f"✅ Created sample labels file: {labels_file}")
    print(
        f"   Contains {len(labels_df)} samples from {labels_df['gse_id'].nunique()} datasets"
    )
else:
    labels_df = pd.read_csv(labels_file)
    print(f"✅ Loaded labels file: {labels_file}")
    print(
        f"   Contains {len(labels_df)} samples from {labels_df['gse_id'].nunique()} datasets"
    )

# Display summary
print("\n" + "=" * 80)
print("LABELS SUMMARY")
print("=" * 80)

summary = labels_df.groupby(["gse_id", "condition"]).size().unstack(fill_value=0)
print("\nSamples per dataset:")
print(summary)

# Check if any datasets have both Alzheimer and Control samples
print("\nDatasets with both conditions:")
both_conditions = summary[(summary["Alzheimer"] > 0) & (summary["Control"] > 0)]
if len(both_conditions) > 0:
    print(both_conditions)
else:
    print("⚠️  No datasets have both Alzheimer and Control samples!")
    print("   Differential expression analysis requires both conditions.")

# Save summary
summary_file = OUTPUT_DIR / "labels_summary.csv"
summary.to_csv(summary_file)
print(f"\n✅ Summary saved to: {summary_file}")

# Save sample list per dataset
for gse_id in labels_df["gse_id"].unique():
    gse_labels = labels_df[labels_df["gse_id"] == gse_id]
    alzheimer_samples = gse_labels[gse_labels["condition"] == "Alzheimer"][
        "sample_id"
    ].tolist()
    control_samples = gse_labels[gse_labels["condition"] == "Control"][
        "sample_id"
    ].tolist()

    print(f"\n{gse_id}:")
    print(f"  Alzheimer: {len(alzheimer_samples)} samples")
    print(f"  Control: {len(control_samples)} samples")

print("\n" + "=" * 80)
print("STEP 5 COMPLETE!")
print("=" * 80)
print("\nNext step: python src/step06_differential_expression.py")
