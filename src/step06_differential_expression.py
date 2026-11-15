"""
STEP 6: DIFFERENTIAL EXPRESSION ANALYSIS (FIXED)
Properly clean and match sample IDs
"""

import pandas as pd
import numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
from pathlib import Path
from datetime import datetime

BASE = Path(r"D:\Alzheimer")
PARSED_DIR = BASE / "outputs" / "03_parsed_matrices"
OUTPUT_DIR = BASE / "outputs" / "06_differential_expression"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 6: DIFFERENTIAL EXPRESSION ANALYSIS (FIXED)")
print(f"Started at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
print("=" * 80)

# Load labels
labels_file = BASE / "data" / "labels.csv"
if not labels_file.exists():
    print("\n❌ labels.csv not found in data directory!")
    print(f"Looking for: {labels_file}")
    exit(1)

full_labels = pd.read_csv(labels_file)
print(
    f"\n✅ Loaded labels: {len(full_labels)} samples from {full_labels['gse_id'].nunique()} datasets"
)
print(f"   Columns: {full_labels.columns.tolist()}")


def clean_sample_id(sample_id):
    """Clean a sample ID by removing quotes and extra characters"""
    if isinstance(sample_id, str):
        return sample_id.replace('"', "").replace("'", "").strip()
    return str(sample_id)


def perform_de_analysis(expression_df, sample_labels):
    """
    Perform differential expression analysis
    """
    results = []

    # Clean expression column names
    expression_df.columns = [clean_sample_id(col) for col in expression_df.columns]

    # Get Alzheimer and Control samples
    alzheimer_samples = sample_labels[sample_labels["condition"] == "Alzheimer"][
        "sample_id"
    ].tolist()
    control_samples = sample_labels[sample_labels["condition"] == "Control"][
        "sample_id"
    ].tolist()

    # Clean the sample IDs from labels as well
    alzheimer_samples = [clean_sample_id(s) for s in alzheimer_samples]
    control_samples = [clean_sample_id(s) for s in control_samples]

    print(f"  Alzheimer samples in labels: {len(alzheimer_samples)}")
    print(f"  Control samples in labels: {len(control_samples)}")

    # Get available samples
    expr_samples = expression_df.columns.tolist()

    # Find matching samples
    alzheimer_available = [s for s in alzheimer_samples if s in expr_samples]
    control_available = [s for s in control_samples if s in expr_samples]

    # Also try case-insensitive matching if needed
    if len(alzheimer_available) == 0 and len(control_available) == 0:
        # Try case-insensitive
        expr_samples_lower = [s.lower() for s in expr_samples]
        alzheimer_available = [
            s for s in alzheimer_samples if s.lower() in expr_samples_lower
        ]
        control_available = [
            s for s in control_samples if s.lower() in expr_samples_lower
        ]

        # Get the actual column names
        if alzheimer_available:
            alzheimer_available = [
                expr_samples[expr_samples_lower.index(s.lower())]
                for s in alzheimer_available
            ]
        if control_available:
            control_available = [
                expr_samples[expr_samples_lower.index(s.lower())]
                for s in control_available
            ]

    print(f"  Alzheimer samples in expression: {len(alzheimer_available)}")
    print(f"  Control samples in expression: {len(control_available)}")

    if len(alzheimer_available) < 2 or len(control_available) < 2:
        print("  ⚠️  Not enough samples for DE analysis (need at least 2 per group)")
        return None

    # Subset expression data
    available_samples = alzheimer_available + control_available
    expr_subset = expression_df[available_samples]

    print(f"  Using {len(available_samples)} samples for DE analysis")

    # Perform t-test for each probe/gene
    for probe in expr_subset.index:
        alzheimer_expr = expr_subset.loc[probe, alzheimer_available].dropna().values
        control_expr = expr_subset.loc[probe, control_available].dropna().values

        if len(alzheimer_expr) > 1 and len(control_expr) > 1:
            # Calculate fold change (with small constant to avoid division by zero)
            mean_alzheimer = np.mean(alzheimer_expr)
            mean_control = np.mean(control_expr)
            log2fc = np.log2((mean_alzheimer + 0.001) / (mean_control + 0.001))

            # T-test
            t_stat, p_value = stats.ttest_ind(
                alzheimer_expr, control_expr, equal_var=False
            )

            results.append(
                {
                    "Probe": probe,
                    "logFC": log2fc,
                    "p_value": p_value,
                    "mean_Alzheimer": mean_alzheimer,
                    "mean_Control": mean_control,
                }
            )

    results_df = pd.DataFrame(results)

    # Adjust p-values
    if len(results_df) > 0:
        results_df["adj_p_value"] = multipletests(
            results_df["p_value"], method="fdr_bh"
        )[1]

        # Add direction
        results_df["direction"] = "NS"
        results_df.loc[
            (results_df["logFC"] > 0.5) & (results_df["adj_p_value"] < 0.05),
            "direction",
        ] = "Up"
        results_df.loc[
            (results_df["logFC"] < -0.5) & (results_df["adj_p_value"] < 0.05),
            "direction",
        ] = "Down"

        # Sort by significance
        results_df = results_df.sort_values("adj_p_value")

    return results_df


# Perform DE for each dataset
print("\n" + "=" * 80)
print("PERFORMING DIFFERENTIAL EXPRESSION ANALYSIS")
print("=" * 80)

de_results = {}

for gse_id in full_labels["gse_id"].unique():
    print(f"\n{'='*40}")
    print(f"Processing {gse_id}...")
    print("=" * 40)

    # Get sample labels for this dataset
    sample_labels = full_labels[full_labels["gse_id"] == gse_id]
    print(f"  Total samples in labels: {len(sample_labels)}")
    print(f"  Conditions: {sample_labels['condition'].unique().tolist()}")

    # Check if both conditions exist
    if (
        "Alzheimer" not in sample_labels["condition"].values
        or "Control" not in sample_labels["condition"].values
    ):
        print(f"  ⚠️  Dataset only has one condition. Skipping DE analysis.")
        continue

    # Load expression data
    expr_file = PARSED_DIR / f"{gse_id}_expression.csv"
    if not expr_file.exists():
        print(f"  ❌ Expression file not found: {expr_file}")
        continue

    expr_df = pd.read_csv(expr_file, index_col=0)

    # Clean the column names immediately after loading
    expr_df.columns = [clean_sample_id(col) for col in expr_df.columns]

    print(f"  Expression data: {expr_df.shape[0]} probes, {expr_df.shape[1]} samples")
    print(f"  Sample IDs (first 5): {expr_df.columns[:5].tolist()}")

    # Perform DE
    results = perform_de_analysis(expr_df.copy(), sample_labels)

    if results is not None and len(results) > 0:
        # Save results
        output_file = OUTPUT_DIR / f"{gse_id}_DE_results.csv"
        results.to_csv(output_file, index=False)
        print(f"  ✅ Saved results: {output_file}")

        de_results[gse_id] = results

        # Summary
        n_sig = len(results[results["adj_p_value"] < 0.05])
        n_up = len(results[(results["adj_p_value"] < 0.05) & (results["logFC"] > 0.5)])
        n_down = len(
            results[(results["adj_p_value"] < 0.05) & (results["logFC"] < -0.5)]
        )
        print(f"  Significant genes: {n_sig} (Up: {n_up}, Down: {n_down})")
    else:
        print(f"  ⚠️  No DE results for {gse_id}")

# Create summary
print("\n" + "=" * 80)
print("SUMMARY")
print("=" * 80)

if de_results:
    summary_data = []
    for gse_id, results in de_results.items():
        n_sig = len(results[results["adj_p_value"] < 0.05])
        n_up = len(results[(results["adj_p_value"] < 0.05) & (results["logFC"] > 0.5)])
        n_down = len(
            results[(results["adj_p_value"] < 0.05) & (results["logFC"] < -0.5)]
        )

        summary_data.append(
            {
                "GSE_ID": gse_id,
                "Total_Genes": len(results),
                "Significant": n_sig,
                "Upregulated": n_up,
                "Downregulated": n_down,
            }
        )

    summary_df = pd.DataFrame(summary_data)
    summary_file = OUTPUT_DIR / "DE_summary.csv"
    summary_df.to_csv(summary_file, index=False)
    print("\nDE Summary:")
    print(summary_df.to_string(index=False))

    # Also print a more detailed summary
    print("\n" + "=" * 80)
    print("DATASETS SUCCESSFULLY PROCESSED")
    print("=" * 80)
    for gse_id in de_results.keys():
        results = de_results[gse_id]
        n_sig = len(results[results["adj_p_value"] < 0.05])
        print(f"  ✅ {gse_id}: {n_sig} significant genes")
else:
    print("\n❌ No DE results were generated!")
    print("\nPossible issues:")
    print("  1. Sample IDs don't match between labels and expression data")
    print("  2. Not enough samples in each condition")
    print("  3. Label file format is incorrect")
    print("\nPlease check your labels.csv file and ensure:")
    print("  - Column names: 'gse_id', 'sample_id', 'condition', 'label'")
    print("  - Sample IDs match exactly with expression data")
    print("  - Both Alzheimer and Control samples exist for each dataset")
    print("  - Sample IDs are cleaned (no quotes)")

print("\n" + "=" * 80)
print("STEP 6 COMPLETE!")
print("=" * 80)
print("\nNext step: python src/step07_visualize_de_results.py")
