"""
STEP 4: EXPLORE EXPRESSION DATA
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

BASE = Path(r"D:\Alzheimer")
PARSED_DIR = BASE / "outputs" / "03_parsed_matrices"
OUTPUT_DIR = BASE / "outputs" / "04_gene_expression"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 4: EXPLORE EXPRESSION DATA")
print("=" * 80)

# Load parsed data
expression_files = list(PARSED_DIR.glob("*_expression.csv"))

print(f"\nFound {len(expression_files)} expression files")

# Create summary
all_stats = []

for expr_file in expression_files:
    gse_id = expr_file.stem.replace("_expression", "")
    print(f"\nAnalyzing {gse_id}...")

    df = pd.read_csv(expr_file, index_col=0)

    # Basic stats
    stats = {
        "GSE_ID": gse_id,
        "Probes": df.shape[0],
        "Samples": df.shape[1],
        "Mean_Expression": df.mean().mean(),
        "Std_Expression": df.std().mean(),
        "Min_Expression": df.min().min(),
        "Max_Expression": df.max().max(),
        "Missing_Values": df.isna().sum().sum(),
    }
    all_stats.append(stats)

    print(f"  Probes: {stats['Probes']}")
    print(f"  Samples: {stats['Samples']}")
    print(f"  Mean expression: {stats['Mean_Expression']:.2f}")
    print(f"  Missing values: {stats['Missing_Values']}")

# Create summary dataframe
summary_df = pd.DataFrame(all_stats)
summary_file = OUTPUT_DIR / "expression_summary.csv"
summary_df.to_csv(summary_file, index=False)
print(f"\n✅ Summary saved to: {summary_file}")

# Create visualization
fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# Plot 1: Number of probes
ax1 = axes[0, 0]
ax1.bar(summary_df["GSE_ID"], summary_df["Probes"])
ax1.set_xlabel("Dataset")
ax1.set_ylabel("Number of Probes")
ax1.set_title("Number of Probes per Dataset")
ax1.tick_params(axis="x", rotation=45)

# Plot 2: Number of samples
ax2 = axes[0, 1]
ax2.bar(summary_df["GSE_ID"], summary_df["Samples"], color="orange")
ax2.set_xlabel("Dataset")
ax2.set_ylabel("Number of Samples")
ax2.set_title("Number of Samples per Dataset")
ax2.tick_params(axis="x", rotation=45)

# Plot 3: Mean expression
ax3 = axes[1, 0]
ax3.bar(summary_df["GSE_ID"], summary_df["Mean_Expression"], color="green")
ax3.set_xlabel("Dataset")
ax3.set_ylabel("Mean Expression")
ax3.set_title("Mean Expression Level")
ax3.tick_params(axis="x", rotation=45)

# Plot 4: Missing values
ax4 = axes[1, 1]
ax4.bar(summary_df["GSE_ID"], summary_df["Missing_Values"], color="red")
ax4.set_xlabel("Dataset")
ax4.set_ylabel("Missing Values")
ax4.set_title("Number of Missing Values")
ax4.tick_params(axis="x", rotation=45)

plt.tight_layout()
plt.savefig(OUTPUT_DIR / "expression_summary_plots.png", dpi=300)
plt.close()
print("✅ Visualization saved")

print("\n" + "=" * 80)
print("STEP 4 COMPLETE!")
print("=" * 80)
print("\nNext step: python src/step05_differential_expression.py")
