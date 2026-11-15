"""
STEP 3: PARSE GSE EXPRESSION MATRICES (FIXED - Clean Sample IDs)
Remove quotes and clean sample IDs
"""

import pandas as pd
import numpy as np
import gzip
import re
from pathlib import Path
from datetime import datetime

BASE = Path(r"D:\Alzheimer")
MATRIX_DIR = BASE / "data" / "matrix"
OUTPUT_DIR = BASE / "outputs" / "03_parsed_matrices"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 3: PARSE GSE EXPRESSION MATRICES (FIXED)")
print(f"Started at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
print("=" * 80)

# Define datasets to process
GSES = [
    "GSE1297",
    "GSE4757",
    "GSE5281",
    "GSE6834",
    "GSE15222",
    "GSE28146",
    "GSE29378",
    "GSE33000",
    "GSE36980",
    "GSE37263",
    "GSE44770",
]


def clean_sample_ids(df):
    """Clean sample IDs by removing quotes and extra characters"""
    # Clean column names
    df.columns = df.columns.str.replace('"', "", regex=False)
    df.columns = df.columns.str.replace("'", "", regex=False)
    df.columns = df.columns.str.strip()

    return df


def parse_series_matrix(file_path):
    """Parse a GEO series matrix file"""
    try:
        print(f"  Parsing: {file_path.name}")

        # Read file
        if str(file_path).endswith(".gz"):
            with gzip.open(file_path, "rt") as f:
                lines = f.readlines()
        else:
            with open(file_path, "r") as f:
                lines = f.readlines()

        # Find expression data
        data_start = None
        data_end = None

        for i, line in enumerate(lines):
            if "!series_matrix_table_begin" in line:
                data_start = i + 1
            if "!series_matrix_table_end" in line:
                data_end = i
                break

        if data_start is None or data_end is None:
            print(f"    ❌ Could not find expression data")
            return None

        # Parse header
        header_line = lines[data_start].strip().split("\t")
        n_samples = len(header_line) - 1
        print(f"    Samples: {n_samples}")
        if n_samples > 0:
            # Show first few sample IDs (clean them for display)
            clean_header = [
                h.replace('"', "").replace("'", "").strip() for h in header_line[1:5]
            ]
            print(f"    Sample IDs (cleaned): {clean_header}...")

        # Parse expression data
        expression_data = []
        for line in lines[data_start + 1 : data_end]:
            if line.strip():
                values = line.strip().split("\t")
                if len(values) == len(header_line):
                    expression_data.append(values)

        print(f"    Genes/Probes: {len(expression_data)}")

        if len(expression_data) == 0:
            print(f"    ❌ No data found")
            return None

        # Convert to DataFrame
        df = pd.DataFrame(expression_data, columns=header_line)
        df.set_index(header_line[0], inplace=True)
        df = df.apply(pd.to_numeric, errors="coerce")

        # 🔧 FIX: Clean sample IDs
        df = clean_sample_ids(df)

        return df

    except Exception as e:
        print(f"    ❌ Error: {e}")
        return None


# Parse each dataset
parsed_data = {}

print("\nProcessing standard mRNA datasets...")
print("-" * 40)

for gse_id in GSES:
    print(f"\nProcessing {gse_id}...")

    # Find matrix file
    matrix_files = list(MATRIX_DIR.glob(f"{gse_id}_series_matrix.txt*"))

    if not matrix_files:
        print(f"  ❌ No matrix file found for {gse_id}")
        continue

    # Prefer uncompressed file
    matrix_file = None
    for f in matrix_files:
        if not str(f).endswith(".gz"):
            matrix_file = f
            break
    if matrix_file is None:
        matrix_file = matrix_files[0]

    # Parse
    df = parse_series_matrix(matrix_file)

    if df is not None:
        # Save parsed data
        output_file = OUTPUT_DIR / f"{gse_id}_expression.csv"
        df.to_csv(output_file)
        print(f"  ✅ Saved to: {output_file}")
        print(f"     Cleaned sample IDs (first 5): {df.columns[:5].tolist()}")
        parsed_data[gse_id] = df

# Handle GSE16759 separately (mRNA part)
print("\n" + "=" * 80)
print("Processing GSE16759 (mRNA part - GPL570)...")
print("-" * 40)

GSE16759_FILE = MATRIX_DIR / "GSE16759-GPL570_series_matrix.txt"
if GSE16759_FILE.exists():
    print(f"\nProcessing GSE16759 (GPL570)...")
    df = parse_series_matrix(GSE16759_FILE)

    if df is not None:
        output_file = OUTPUT_DIR / "GSE16759_expression.csv"
        df.to_csv(output_file)
        print(f"  ✅ Saved to: {output_file}")
        print(f"     Cleaned sample IDs (first 5): {df.columns[:5].tolist()}")
        parsed_data["GSE16759"] = df
else:
    print(f"  ❌ File not found: {GSE16759_FILE}")

# Save summary
summary_data = []
for gse_id, df in parsed_data.items():
    summary_data.append(
        {"GSE_ID": gse_id, "Probes": df.shape[0], "Samples": df.shape[1]}
    )

summary_df = pd.DataFrame(summary_data)
summary_file = OUTPUT_DIR / "parsing_summary.csv"
summary_df.to_csv(summary_file, index=False)

print("\n" + "=" * 80)
print("SUMMARY")
print("=" * 80)
print(f"  Total datasets processed: {len(parsed_data)}")
print(f"  Output saved: {OUTPUT_DIR}")
print("\nDatasets processed:")
print(summary_df.to_string(index=False))

print("\n✅ STEP 3 COMPLETE!")
print("\nNext step: Re-run step 4, 5, and 6")
