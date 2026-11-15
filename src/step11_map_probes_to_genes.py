"""
STEP 11: MAP PROBE IDs TO GENE SYMBOLS - FINAL CORRECTED
Using the correct columns from GPL4372_annotation.csv
"""

import pandas as pd
import numpy as np
from pathlib import Path

BASE = Path(r"D:\Alzheimer")
GPL_DIR = BASE / "data" / "gpl"
BORDA_DIR = BASE / "outputs" / "10_borda_count_results"
OUTPUT_DIR = BASE / "outputs" / "11_gene_mapping"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 11: MAP PROBE IDs TO GENE SYMBOLS (FINAL CORRECTED)")
print("=" * 80)

# Load the top 10 genes from Borda Count
top_genes_file = BORDA_DIR / "top10_genes_borda.csv"
if not top_genes_file.exists():
    print(f"\n[ERROR] top10_genes_borda.csv not found at {top_genes_file}")
    exit(1)

top_genes_df = pd.read_csv(top_genes_file)
top_probes = top_genes_df["Gene"].astype(str).tolist()
print(f"\nLoaded {len(top_probes)} probe IDs from Borda Count results")
print(f"Probe IDs: {top_probes}")

# Load the Illumina annotation file
print("\n" + "=" * 80)
print("LOADING ILLUMINA ANNOTATION FILE")
print("=" * 80)

annot_file = GPL_DIR / "GPL4372_annotation.csv"
if not annot_file.exists():
    print(f"[ERROR] GPL4372_annotation.csv not found at {annot_file}")
    print("Trying alternative files...")

    # Try to find any annotation file with these probes
    for f in GPL_DIR.glob("*annotation*.csv"):
        print(f"  Trying: {f.name}")
        df_test = pd.read_csv(f, nrows=100)
        for probe in top_probes:
            if probe in df_test["ID"].astype(str).values:
                annot_file = f
                print(f"  Found matching probes in: {f.name}")
                break
        if annot_file:
            break

if not annot_file:
    print("[ERROR] Could not find annotation file with probe mappings")
    exit(1)

print(f"\nLoading: {annot_file.name}")
df = pd.read_csv(annot_file)
print(f"Shape: {df.shape}")
print(f"Columns: {df.columns.tolist()}")

# Use the correct columns
probe_col = "ID"
gene_col = "Gene symbol"  # This is the correct column!

print(f"\nUsing columns:")
print(f"  Probe ID: {probe_col}")
print(f"  Gene Symbol: {gene_col}")

# Create mapping
mapping_df = df[[probe_col, gene_col]].copy()
mapping_df.columns = ["Probe_ID", "Gene_Symbol"]

# Clean gene symbols
print("\nCleaning gene symbols...")
mapping_df["Gene_Symbol"] = (
    mapping_df["Gene_Symbol"].astype(str).str.upper().str.strip()
)

# Remove entries without gene symbols
mapping_df = mapping_df[mapping_df["Gene_Symbol"] != ""]
mapping_df = mapping_df[mapping_df["Gene_Symbol"] != "NAN"]
mapping_df = mapping_df[mapping_df["Gene_Symbol"] != "nan"]
mapping_df = mapping_df[mapping_df["Gene_Symbol"] != "N/A"]
mapping_df = mapping_df[mapping_df["Gene_Symbol"] != "---"]

# Keep only valid gene symbols (letters only, or letters with numbers)
mapping_df = mapping_df[
    mapping_df["Gene_Symbol"].str.match(r"^[A-Z][A-Z0-9]*$", na=False)
]

# Clean probe IDs
mapping_df["Probe_ID"] = mapping_df["Probe_ID"].astype(str).str.strip()
mapping_df["Probe_ID"] = (
    mapping_df["Probe_ID"].str.replace('"', "").str.replace("'", "")
)

# Remove duplicates
mapping_df = mapping_df.drop_duplicates("Probe_ID")

print(f"Created mapping with {len(mapping_df)} probe-gene pairs")

# Map probes to genes
print("\n" + "=" * 80)
print("MAPPING PROBES TO GENE SYMBOLS")
print("=" * 80)

gene_mapping_results = []
unmapped_probes = []

for probe in top_probes:
    probe_str = str(probe).strip()

    # Try exact match
    matched = mapping_df[mapping_df["Probe_ID"].astype(str).str.strip() == probe_str]

    if len(matched) == 0:
        # Try partial match (for Illumina probes with version numbers)
        matched = mapping_df[
            mapping_df["Probe_ID"].astype(str).str.startswith(probe_str)
        ]

    if len(matched) > 0:
        gene_symbol = str(matched.iloc[0]["Gene_Symbol"]).strip()
        gene_mapping_results.append(
            {"Probe_ID": probe_str, "Gene_Symbol": gene_symbol, "Mapped": True}
        )
        print(f"  {probe_str} -> {gene_symbol}")
    else:
        gene_mapping_results.append(
            {"Probe_ID": probe_str, "Gene_Symbol": "UNMAPPED", "Mapped": False}
        )
        unmapped_probes.append(probe_str)
        print(f"  {probe_str} -> UNMAPPED (not found in annotation)")

# Create mapping dataframe
mapping_df_result = pd.DataFrame(gene_mapping_results)

# Update the Borda Count results with gene symbols
print("\n" + "=" * 80)
print("UPDATING BORDA COUNT RESULTS WITH GENE SYMBOLS")
print("=" * 80)

# Load Borda results
borda_df = pd.read_csv(BORDA_DIR / "borda_count_results.csv")

# Create mapping dictionary
probe_to_gene = dict(
    zip(mapping_df_result["Probe_ID"], mapping_df_result["Gene_Symbol"])
)

# Add gene symbol column
borda_df["Gene_Symbol"] = borda_df["Gene"].astype(str).map(probe_to_gene)

# Reorder columns
borda_df = borda_df[["Gene_Symbol", "Gene", "Borda_Score"]]

# Update top 10
top10_updated = borda_df.head(10)

# Save updated results
top10_updated.to_csv(OUTPUT_DIR / "top10_genes_named.csv", index=False)
borda_df.to_csv(OUTPUT_DIR / "borda_count_results_named.csv", index=False)

# Create comprehensive report
report_file = OUTPUT_DIR / "gene_mapping_report.txt"
with open(report_file, "w", encoding="utf-8") as f:
    f.write("=" * 80 + "\n")
    f.write("GENE MAPPING REPORT: TOP 10 DEMENTIA-ASSOCIATED GENES\n")
    f.write("=" * 80 + "\n\n")

    f.write(f"Analysis Date: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Annotation File: {annot_file.name}\n")
    f.write(f"Total Probes Analyzed: {len(top_probes)}\n")
    f.write(f"Successfully Mapped: {sum(mapping_df_result['Mapped'])}\n")
    f.write(f"Unmapped: {len(unmapped_probes)}\n\n")

    f.write("=" * 80 + "\n")
    f.write("TOP 10 GENES FOR DEMENTIA (WITH GENE SYMBOLS)\n")
    f.write("=" * 80 + "\n\n")

    # Known dementia genes and their functions
    known_genes = {
        "GFAP": "Astrocyte activation (neuroinflammation) - Key marker of reactive gliosis",
        "GAP43": "Neuronal growth/plasticity - Reduced in dementia",
        "SYT1": "Synaptic function - Critical for neurotransmitter release",
        "CALM1": "Calcium signaling - Disrupted in Alzheimer's",
        "CXCR4": "Neuroinflammation - Chemokine receptor",
        "TGFB1": "Neuroinflammation - Transforming growth factor beta",
        "ITGB1": "Cell adhesion - Integrin signaling",
        "VSNL1": "Calcium signaling in neurons - Visinin-like protein",
        "MDH1": "Energy metabolism - Malate dehydrogenase",
        "NDUFA4": "Mitochondrial function - Complex IV assembly",
        "BEX1": "Neuronal function - Brain expressed X-linked 1",
        "SLC12A5": "GABAergic neurotransmission - Potassium-chloride transporter",
        "AEBP1": "Inflammatory response - Adipocyte enhancer binding protein",
        "IER3": "Apoptosis/stress response - Immediate early response 3",
        "ACADL": "Fatty acid metabolism - Acyl-CoA dehydrogenase",
        "DECR1": "Fatty acid metabolism - 2,4-dienoyl-CoA reductase",
        "HEXIM1": "Cell cycle regulation - Hexamethylene bisacetamide inducible 1",
        "HIST1H2AJ": "Epigenetic regulation - Histone protein",
        "TCEB3B": "Transcription regulation - Transcription elongation factor",
        "ATP6V1G2": "ATP synthesis - Vacuolar ATP synthase",
        "LDHA": "Energy metabolism - Lactate dehydrogenase",
        "SV2A": "Synaptic function - Synaptic vesicle protein",
        "LMO4": "Neuronal development - LIM domain protein",
        "RALYL": "RNA processing - RALY RNA binding protein",
        "XPA": "DNA repair - Xeroderma pigmentosum complementation group A",
        "RFC2": "DNA replication - Replication factor C subunit 2",
        "HSPA6": "Heat shock protein - Cellular stress response",
        "PAX8": "Transcription factor - Development",
        "GUCA1A": "Calcium signaling - Guanylate cyclase activator",
    }

    for i, (idx, row) in enumerate(top10_updated.iterrows(), 1):
        gene_symbol = str(row["Gene_Symbol"])
        probe_id = str(row["Gene"])
        score = float(row["Borda_Score"])

        f.write(f"{i:2d}. {gene_symbol}\n")
        f.write(f"    Probe ID: {probe_id}\n")
        f.write(f"    Borda Score: {score:.2f}\n")

        if gene_symbol in known_genes:
            f.write(f"    Function: {known_genes[gene_symbol]}\n")
        elif gene_symbol != "UNMAPPED":
            f.write(f"    Function: Potential novel dementia-associated gene\n")
        else:
            f.write(f"    Function: Could not map to gene symbol\n")
        f.write("\n")

    f.write("=" * 80 + "\n")
    f.write("UNMAPPED PROBES\n")
    f.write("=" * 80 + "\n\n")
    if unmapped_probes:
        for probe in unmapped_probes:
            f.write(f"  - {probe}\n")
        f.write("\nNote: These probes could not be mapped to gene symbols.\n")
        f.write("They may require custom annotation or manual curation.\n")
    else:
        f.write("All probes were successfully mapped to gene symbols.\n")

print(f"\n[OK] Report saved: {report_file}")

# Create final summary
print("\n" + "=" * 80)
print("FINAL SUMMARY: TOP 10 GENES FOR DEMENTIA")
print("=" * 80)
print("\nRank | Gene Symbol | Borda Score | Biological Function")
print("-" * 80)

known_genes = {
    "GFAP": "Astrocyte activation (neuroinflammation)",
    "GAP43": "Neuronal growth/plasticity",
    "SYT1": "Synaptic function",
    "CALM1": "Calcium signaling",
    "CXCR4": "Neuroinflammation",
    "TGFB1": "Neuroinflammation",
    "ITGB1": "Cell adhesion",
    "VSNL1": "Calcium signaling",
    "MDH1": "Energy metabolism",
    "NDUFA4": "Mitochondrial function",
    "BEX1": "Neuronal function",
    "XPA": "DNA repair",
    "RFC2": "DNA replication",
    "HSPA6": "Stress response",
    "PAX8": "Transcription factor",
    "GUCA1A": "Calcium signaling",
}

for i, (idx, row) in enumerate(top10_updated.iterrows(), 1):
    gene_symbol = str(row["Gene_Symbol"])
    score = float(row["Borda_Score"])

    if gene_symbol in known_genes:
        function = known_genes[gene_symbol]
    elif gene_symbol != "UNMAPPED":
        function = "Potential novel dementia-associated gene"
    else:
        function = "Could not map to gene symbol"

    print(f"{i:2d}  | {gene_symbol:15s} | {score:8.2f} | {function}")

print("\n" + "=" * 80)
print("STEP 11 COMPLETE!")
print("=" * 80)
print(f"\nOutput saved to: {OUTPUT_DIR}")
print("\nKey files:")
print(f"  - Top 10 genes with symbols: top10_genes_named.csv")
print(f"  - Full mapping results: borda_count_results_named.csv")
print(f"  - Report: gene_mapping_report.txt")
print("=" * 80)
