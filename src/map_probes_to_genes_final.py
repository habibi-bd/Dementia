# ============================================================
# STEP 10.17 — TOP PROBES → GENE SYMBOL MAPPING
# ADAPTED FOR ALZHEIMER DATASET
# ============================================================

from pathlib import Path
import pandas as pd
import numpy as np

# ------------------------------------------------------------
# PATHS - ADAPTED FOR ALZHEIMER
# ------------------------------------------------------------

BASE_DIR = Path(r"D:\Alzheimer")

# DE results directory
DE_DIR = BASE_DIR / "outputs" / "06_differential_expression"

# Mapped gene expression directory (contains gene symbols)
MAPPED_DIR = BASE_DIR / "outputs" / "03b_mapped_genes"

# GPL annotation directory
GPL_DIR = BASE_DIR / "data" / "gpl"

# Output directory
OUT_DIR = BASE_DIR / "outputs" / "10_top_gene_mapping"
OUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 10.17 — TOP PROBES → GENE SYMBOL MAPPING")
print("=" * 80)
print(f"\nDE Directory: {DE_DIR}")
print(f"Mapped Directory: {MAPPED_DIR}")
print(f"GPL Directory: {GPL_DIR}")
print(f"Output Directory: {OUT_DIR}")

# ------------------------------------------------------------
# DATASETS
# ------------------------------------------------------------

DATASETS = [
    "GSE1297",
    "GSE4757",
    "GSE5281",
    "GSE6834",
    "GSE15222",
    "GSE16759",
    "GSE28146",
    "GSE29378",
    "GSE33000",
    "GSE36980",
    "GSE37263",
    "GSE44770",
]

# ------------------------------------------------------------
# FIND COLUMN
# ------------------------------------------------------------


def find_column(df, candidates):
    """Find a column by trying multiple candidate names."""
    normalized = {
        str(c).strip().lower().replace("_", "").replace(".", "").replace("-", ""): c
        for c in df.columns
    }

    for candidate in candidates:
        key = candidate.lower().replace("_", "").replace(".", "").replace("-", "")

        if key in normalized:
            return normalized[key]

    return None


# ============================================================
# LOAD GPL ANNOTATION FOR GENE SYMBOLS
# ============================================================

print("\n" + "=" * 80)
print("LOADING GPL ANNOTATION")
print("=" * 80)

# Load GPL4372 annotation (Illumina - most datasets)
gpl_file = GPL_DIR / "GPL4372_annotation.csv"
if gpl_file.exists():
    print(f"Loading: {gpl_file.name}")
    gpl_df = pd.read_csv(gpl_file)

    # Create probe to gene mapping
    probe_col = find_column(gpl_df, ["ID", "Probe_ID", "ProbeID"])
    gene_col = find_column(gpl_df, ["Gene symbol", "GeneSymbol", "Gene_Symbol"])

    if probe_col and gene_col:
        probe_to_gene = (
            gpl_df[[probe_col, gene_col]]
            .dropna()
            .drop_duplicates(subset=[probe_col])
            .set_index(probe_col)[gene_col]
            .to_dict()
        )
        print(f"Created mapping with {len(probe_to_gene)} probe-gene pairs")
    else:
        print(f"[WARNING] Could not find probe/gene columns in GPL file")
        probe_to_gene = {}
else:
    print(f"[WARNING] GPL file not found: {gpl_file}")
    probe_to_gene = {}

# Also try to load GPL570 for Affymetrix datasets
gpl570_file = GPL_DIR / "GPL570_annotation.csv"
if gpl570_file.exists():
    print(f"\nAlso loading: {gpl570_file.name}")
    gpl570_df = pd.read_csv(gpl570_file, low_memory=False)

    probe_col = find_column(gpl570_df, ["ID", "Probe_ID", "ProbeID"])
    gene_col = find_column(gpl570_df, ["Gene Symbol", "GeneSymbol", "Gene_Symbol"])

    if probe_col and gene_col:
        probe_to_gene_570 = (
            gpl570_df[[probe_col, gene_col]]
            .dropna()
            .drop_duplicates(subset=[probe_col])
            .set_index(probe_col)[gene_col]
            .to_dict()
        )
        # Merge with existing mapping (prefer GPL4372 for Illumina, but add Affymetrix)
        probe_to_gene.update(probe_to_gene_570)
        print(f"Added {len(probe_to_gene_570)} Affymetrix probe-gene pairs")
        print(f"Total mapping: {len(probe_to_gene)} probe-gene pairs")

# ============================================================
# LOAD TOP PROBES FROM EACH DE FILE
# ============================================================

print("\n" + "=" * 80)
print("PROCESSING DATASETS")
print("=" * 80)

all_results = []

for gse in DATASETS:
    print(f"\n{'=' * 70}")
    print(f"Processing: {gse}")
    print("=" * 70)

    de_file = DE_DIR / f"{gse}_DE_results.csv"

    # Try alternative naming
    if not de_file.exists():
        de_file = DE_DIR / f"{gse}_DE.csv"

    if not de_file.exists():
        print(f"[WARNING] Missing DE file: {gse}")
        continue

    de = pd.read_csv(de_file)
    print(f"DE columns: {list(de.columns)}")

    # --------------------------------------------------------
    # PROBE COLUMN
    # --------------------------------------------------------
    probe_col = find_column(de, ["Probe", "ProbeID", "Probe_ID", "ID", "ID_REF"])

    if probe_col is None:
        print(f"[WARNING] No probe column found for {gse}")
        continue

    # --------------------------------------------------------
    # LOGFC
    # --------------------------------------------------------
    logfc_col = find_column(de, ["logFC", "log2FC", "log_fold_change"])

    if logfc_col is None:
        print(f"[WARNING] No logFC column found for {gse}")
        continue

    # --------------------------------------------------------
    # ADJUSTED P
    # --------------------------------------------------------
    adjp_col = find_column(
        de, ["adj_p_value", "adj.P.Val", "FDR", "adjPValue", "adjusted_p_value"]
    )

    if adjp_col is None:
        print(f"[WARNING] No adjusted p-value column found for {gse}")
        # Try p_value as fallback
        pval_col = find_column(de, ["p_value", "PValue", "pval"])
        if pval_col:
            print(f"Using p_value column instead: {pval_col}")
            adjp_col = pval_col
        else:
            continue

    # --------------------------------------------------------
    # CLEAN
    # --------------------------------------------------------
    de[probe_col] = (
        de[probe_col].astype(str).str.strip().str.replace('"', "").str.replace("'", "")
    )

    de[logfc_col] = pd.to_numeric(de[logfc_col], errors="coerce")

    de[adjp_col] = pd.to_numeric(de[adjp_col], errors="coerce")

    de = de.dropna(subset=[probe_col, logfc_col, adjp_col])

    # --------------------------------------------------------
    # EFFECT SIZE RANKING
    # --------------------------------------------------------
    de["abs_logFC"] = de[logfc_col].abs()
    de = de.sort_values("abs_logFC", ascending=False)

    # --------------------------------------------------------
    # TOP 10
    # --------------------------------------------------------
    top = de.head(10).copy()
    top["GSE"] = gse

    top = top.rename(
        columns={probe_col: "Probe", logfc_col: "logFC", adjp_col: "adj_p_value"}
    )

    # --------------------------------------------------------
    # MAP PROBES TO GENES
    # --------------------------------------------------------
    # Clean probes for mapping
    top["Probe"] = top["Probe"].astype(str).str.strip()

    # Map using the GPL annotation
    top["GeneSymbol"] = top["Probe"].map(probe_to_gene)

    # Also try to match by partial matching (for Illumina probes with version numbers)
    for idx, row in top[top["GeneSymbol"].isna()].iterrows():
        probe = row["Probe"]
        # Try to find by removing last digit (Illumina sometimes changes last digit)
        if probe.isdigit() and len(probe) > 1:
            probe_base = probe[:-1]
            for p, gene in probe_to_gene.items():
                if str(p).startswith(probe_base):
                    top.at[idx, "GeneSymbol"] = gene
                    break

    # If still no mapping, use a fallback
    top["GeneSymbol"] = top["GeneSymbol"].fillna("UNMAPPED")

    # --------------------------------------------------------
    # SAVE DATASET RESULT
    # --------------------------------------------------------
    result = top[["GSE", "Probe", "GeneSymbol", "logFC", "adj_p_value"]]

    result.to_csv(OUT_DIR / f"{gse}_top10_probe_gene.csv", index=False)

    print(f"\nTop 10 genes for {gse}:")
    print(result[["GeneSymbol", "logFC", "adj_p_value"]].to_string(index=False))

    all_results.append(result)

# ============================================================
# COMBINE
# ============================================================

if not all_results:
    raise RuntimeError("No datasets were successfully processed.")

final = pd.concat(all_results, ignore_index=True)

# ------------------------------------------------------------
# SAVE
# ------------------------------------------------------------

final.to_csv(OUT_DIR / "ALL_DATASETS_top10_probe_gene.csv", index=False)

# ============================================================
# SUMMARY STATISTICS
# ============================================================

print("\n" + "=" * 80)
print("SUMMARY STATISTICS")
print("=" * 80)

# Count mapped vs unmapped
mapped_count = final[final["GeneSymbol"] != "UNMAPPED"].shape[0]
unmapped_count = final[final["GeneSymbol"] == "UNMAPPED"].shape[0]
total_count = final.shape[0]

print(f"\nTotal probes: {total_count}")
print(f"Mapped to genes: {mapped_count} ({mapped_count/total_count*100:.1f}%)")
print(f"Unmapped: {unmapped_count} ({unmapped_count/total_count*100:.1f}%)")

# Count unique genes
unique_genes = final[final["GeneSymbol"] != "UNMAPPED"]["GeneSymbol"].nunique()
print(f"Unique gene symbols: {unique_genes}")

# Find most frequently appearing genes
gene_freq = (
    final[final["GeneSymbol"] != "UNMAPPED"]["GeneSymbol"].value_counts().head(10)
)
print(f"\nMost frequently appearing genes across datasets:")
for gene, count in gene_freq.items():
    print(f"  {gene}: {count} datasets")

# ============================================================
# PRINT ALL RESULTS
# ============================================================

print("\n" + "=" * 80)
print("TOP 10 PROBES → GENE SYMBOLS - ALL DATASETS")
print("=" * 80)
print("\n")

# Group by GSE for better display
for gse in DATASETS:
    subset = final[final["GSE"] == gse]
    if len(subset) > 0:
        print(f"\n{gse}:")
        print(subset[["GeneSymbol", "logFC", "adj_p_value"]].to_string(index=False))

print("\n" + "=" * 80)
print("OUTPUT")
print("=" * 80)
print(f"\nOutput saved to: {OUT_DIR}")
print(f"  - ALL_DATASETS_top10_probe_gene.csv")
print(f"  - {gse}_top10_probe_gene.csv (for each dataset)")

print("\n" + "=" * 80)
print("STEP COMPLETE!")
print("=" * 80)
