"""
STEP 2B: MAP PROBE IDs TO GENE SYMBOLS - COMPLETE FIX
Handle quotes and all GPL formats properly
"""

import pandas as pd
import numpy as np
from pathlib import Path
import gzip
import re

BASE = Path(r"D:\Alzheimer")
PARSED_DIR = BASE / "outputs" / "03_parsed_matrices"
GPL_DIR = BASE / "data" / "gpl"
OUTPUT_DIR = BASE / "outputs" / "03b_mapped_genes"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 2B: MAP PROBE IDs TO GENE SYMBOLS - COMPLETE FIX")
print("=" * 80)

# ============================================================
# 1. Define dataset to GPL mapping
# ============================================================

print("\n" + "=" * 80)
print("DATASET TO GPL MAPPING")
print("=" * 80)

dataset_gpl = {
    "GSE1297": "GPL96",
    "GSE4757": "GPL570",
    "GSE5281": "GPL570",
    "GSE6834": "GPL4757",
    "GSE15222": "GPL2700",
    "GSE16759": "GPL570",
    "GSE28146": "GPL570",
    "GSE29378": "GPL6947",
    "GSE33000": "GPL4372",
    "GSE36980": "GPL6244",
    "GSE37263": "GPL5175",
    "GSE44770": "GPL4372",
}

print("Dataset -> GPL mapping:")
for gse, gpl in dataset_gpl.items():
    print(f"  {gse} -> {gpl}")

# ============================================================
# 2. Load ALL GPL annotation files - FIXED
# ============================================================

print("\n" + "=" * 80)
print("LOADING GPL ANNOTATION FILES")
print("=" * 80)


def load_gpl_annotation(gpl_id):
    """Load annotation file for a given GPL ID"""
    print(f"\n  Loading {gpl_id}...")

    # Find annotation files for this GPL
    gpl_files = list(GPL_DIR.glob(f"{gpl_id}*"))

    if not gpl_files:
        print(f"    [ERROR] No files found for {gpl_id}")
        return None

    print(f"    Found files: {[f.name for f in gpl_files[:3]]}")

    # Try to find the annotation file
    annot_file = None

    # Priority: look for annotation CSV first
    for f in gpl_files:
        if "annotation" in f.name.lower() and f.suffix == ".csv":
            annot_file = f
            break

    # If not found, look for any CSV
    if annot_file is None:
        for f in gpl_files:
            if f.suffix == ".csv":
                annot_file = f
                break

    # If not found, look for .txt or .soft
    if annot_file is None:
        for f in gpl_files:
            if f.suffix in [".txt", ".soft"] and "annot" in f.name.lower():
                annot_file = f
                break

    # For GPL2700, GPL4757, GPL5175 - they might be in a different format
    if annot_file is None and gpl_files:
        # Try .txt files
        for f in gpl_files:
            if f.suffix == ".txt":
                annot_file = f
                break

    if annot_file is None and gpl_files:
        annot_file = gpl_files[0]

    if annot_file is None:
        print(f"    [ERROR] No readable file for {gpl_id}")
        return None

    print(f"    Using: {annot_file.name}")

    try:
        # Read file based on extension
        if annot_file.suffix == ".csv":
            df = pd.read_csv(annot_file, low_memory=False)
        elif annot_file.suffix == ".gz":
            # Try different approaches for gz files
            try:
                # Try with tab separator
                df = pd.read_csv(
                    annot_file,
                    compression="gzip",
                    sep="\t",
                    low_memory=False,
                    header=None,
                )
            except:
                try:
                    # Try with comma separator
                    df = pd.read_csv(
                        annot_file, compression="gzip", low_memory=False, header=None
                    )
                except:
                    # Try reading as text and parsing
                    with gzip.open(annot_file, "rt") as f:
                        lines = f.readlines()
                    # Find the header line
                    data_lines = []
                    for line in lines:
                        if not line.startswith("#") and not line.startswith("!"):
                            data_lines.append(line.strip().split("\t"))
                    if data_lines:
                        df = pd.DataFrame(data_lines)
                    else:
                        df = None
        else:  # .txt or .soft
            try:
                # Try tab separator first
                df = pd.read_csv(
                    annot_file, sep="\t", low_memory=False, encoding="utf-8"
                )
            except:
                try:
                    # Try with different encoding
                    df = pd.read_csv(
                        annot_file, sep="\t", encoding="latin-1", low_memory=False
                    )
                except:
                    # Try without separator (fixed width)
                    df = pd.read_csv(
                        annot_file, sep=None, engine="python", low_memory=False
                    )

        if df is None or len(df) == 0:
            print(f"    [ERROR] Could not read file")
            return None

        print(f"    Shape: {df.shape}")
        print(f"    Columns: {df.columns.tolist()[:5]}...")

        # Find probe ID column
        probe_col = None
        for col in df.columns:
            col_lower = str(col).lower()
            if "id" in col_lower and not any(
                x in col_lower
                for x in ["gene", "go:", "unigene", "function", "process", "component"]
            ):
                probe_col = col
                break

        if probe_col is None:
            # Look for common column names
            for col in df.columns:
                if col in [
                    "ID",
                    "Probe_ID",
                    "Probe ID",
                    "PROBE_ID",
                    "ProbeName",
                    "Name",
                ]:
                    probe_col = col
                    break

        if probe_col is None:
            probe_col = df.columns[0]

        # Find gene symbol column
        gene_col = None
        for col in df.columns:
            col_lower = str(col).lower()
            if "gene symbol" in col_lower or "gene_symbol" in col_lower:
                gene_col = col
                break

        if gene_col is None:
            for col in df.columns:
                col_lower = str(col).lower()
                if "symbol" in col_lower and "gene" in col_lower:
                    gene_col = col
                    break

        if gene_col is None:
            for col in df.columns:
                if col in ["Gene Symbol", "GeneSymbol", "Gene", "SYMBOL"]:
                    gene_col = col
                    break

        if gene_col is None:
            # Try the second column if it contains gene-like names
            if len(df.columns) >= 2:
                # Check if second column has gene symbols
                sample_vals = df.iloc[:20, 1].astype(str).str.upper()
                if sample_vals.str.match(r"^[A-Z][A-Z0-9]*$").any():
                    gene_col = df.columns[1]

        if gene_col is None:
            print(
                f"    [WARN] Could not find gene column, using column {df.columns[1]}"
            )
            gene_col = df.columns[1]

        print(f"    Using columns: Probe='{probe_col}', Gene='{gene_col}'")

        # Create mapping
        mapping = df[[probe_col, gene_col]].copy()
        mapping.columns = ["Probe_ID", "Gene_Symbol"]

        # Clean
        mapping["Probe_ID"] = mapping["Probe_ID"].astype(str).str.strip()
        mapping["Probe_ID"] = (
            mapping["Probe_ID"].str.replace('"', "").str.replace("'", "")
        )
        mapping["Gene_Symbol"] = (
            mapping["Gene_Symbol"].astype(str).str.upper().str.strip()
        )
        mapping["Gene_Symbol"] = (
            mapping["Gene_Symbol"].str.split("///").str[0].str.strip()
        )
        mapping["Gene_Symbol"] = (
            mapping["Gene_Symbol"].str.split("/").str[0].str.strip()
        )
        mapping["Gene_Symbol"] = (
            mapping["Gene_Symbol"].str.split(" ").str[0].str.strip()
        )

        # Remove invalid
        mapping = mapping[mapping["Gene_Symbol"] != ""]
        mapping = mapping[mapping["Gene_Symbol"] != "NAN"]
        mapping = mapping[mapping["Gene_Symbol"] != "nan"]
        mapping = mapping[mapping["Gene_Symbol"] != "---"]
        mapping = mapping.drop_duplicates("Probe_ID")

        print(f"    Created mapping with {len(mapping)} probe-gene pairs")
        return mapping

    except Exception as e:
        print(f"    [ERROR] {e}")
        return None


# Load all GPLs
all_mappings = {}

for gpl_id in set(dataset_gpl.values()):
    mapping = load_gpl_annotation(gpl_id)
    if mapping is not None:
        all_mappings[gpl_id] = mapping

print(f"\nLoaded {len(all_mappings)} GPL mappings")

# ============================================================
# 3. Map each dataset using its GPL - FIXED with quote removal
# ============================================================

print("\n" + "=" * 80)
print("MAPPING EACH DATASET")
print("=" * 80)


def clean_probe_id(probe):
    """Remove quotes and clean probe ID"""
    probe_str = str(probe).strip()
    probe_str = probe_str.replace('"', "").replace("'", "")
    return probe_str


def map_probes_to_genes(expression_df, mapping_df):
    """Map probe IDs to gene symbols in expression data"""
    # Clean expression probe IDs
    expression_df.index = expression_df.index.astype(str).str.strip()
    expression_df.index = expression_df.index.str.replace('"', "").str.replace("'", "")

    # Clean mapping probe IDs
    mapping_df["Probe_ID"] = mapping_df["Probe_ID"].astype(str).str.strip()
    mapping_df["Probe_ID"] = (
        mapping_df["Probe_ID"].str.replace('"', "").str.replace("'", "")
    )

    # Merge
    merged = expression_df.merge(
        mapping_df, left_index=True, right_on="Probe_ID", how="inner"
    )

    if len(merged) == 0:
        return None

    # Group by gene symbol
    merged = merged.set_index("Gene_Symbol")
    merged = merged.drop(["Probe_ID"], axis=1, errors="ignore")

    # Aggregate by mean
    gene_expr = merged.groupby(merged.index).mean()

    return gene_expr


summary_data = []

for gse_id, gpl_id in dataset_gpl.items():
    print(f"\nProcessing {gse_id} (GPL: {gpl_id})...")

    # Get mapping for this GPL
    if gpl_id not in all_mappings:
        print(f"  [ERROR] No mapping for GPL {gpl_id}")
        continue

    mapping_df = all_mappings[gpl_id]

    # Load expression data
    expr_file = PARSED_DIR / f"{gse_id}_expression.csv"
    if not expr_file.exists():
        print(f"  [ERROR] Expression file not found")
        continue

    df = pd.read_csv(expr_file, index_col=0)
    print(f"  Original: {df.shape[0]} probes, {df.shape[1]} samples")
    print(f"  Sample probes: {df.index[:5].tolist()}")

    # Map to genes (quotes will be removed inside the function)
    mapped_df = map_probes_to_genes(df, mapping_df)

    if mapped_df is not None and len(mapped_df) > 0:
        print(f"  Mapped: {mapped_df.shape[0]} genes, {mapped_df.shape[1]} samples")

        # Save
        output_file = OUTPUT_DIR / f"{gse_id}_mapped_expression.csv"
        mapped_df.to_csv(output_file)
        print(f"  [OK] Saved to: {output_file}")

        summary_data.append(
            {
                "GSE_ID": gse_id,
                "GPL_ID": gpl_id,
                "Genes_Mapped": mapped_df.shape[0],
                "Samples": mapped_df.shape[1],
                "Unmapped_Probes": df.shape[0] - mapped_df.shape[0],
            }
        )
    else:
        print(f"  [ERROR] No genes could be mapped!")
        print(f"  First 5 probes: {df.index[:5].tolist()}")

# ============================================================
# 4. Summary
# ============================================================

print("\n" + "=" * 80)
print("MAPPING SUMMARY")
print("=" * 80)

if summary_data:
    summary_df = pd.DataFrame(summary_data)
    print("\nMapping Summary:")
    print(summary_df.to_string(index=False))
    summary_df.to_csv(OUTPUT_DIR / "mapping_summary.csv", index=False)
else:
    print("[ERROR] No datasets were successfully mapped!")

print("\n" + "=" * 80)
print("STEP 2B COMPLETE!")
print("=" * 80)
