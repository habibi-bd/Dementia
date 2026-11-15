# """
# DIRECT PROBE TO GENE MAPPING
# Using GPL4372_annotation.csv which we know contains the probes
# """

# import pandas as pd
# from pathlib import Path

# # Paths
# PROJECT_DIR = Path(r"D:\Alzheimer")
# GPL_DIR = PROJECT_DIR / "data" / "gpl"
# BORDA_DIR = PROJECT_DIR / "outputs" / "10_borda_count_results"
# OUTPUT_DIR = PROJECT_DIR / "outputs" / "final_gene_mapping"
# OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# print("=" * 80)
# print("DIRECT PROBE TO GENE MAPPING")
# print("=" * 80)

# # 1. Load the top probes
# borda_file = BORDA_DIR / "top10_genes_borda.csv"
# if not borda_file.exists():
#     print(f"[ERROR] {borda_file} not found")
#     exit(1)

# top_probes_df = pd.read_csv(borda_file)
# top_probes = top_probes_df["Gene"].astype(str).tolist()
# print(f"\nTop 10 Probes:")
# for i, probe in enumerate(top_probes, 1):
#     print(f"  {i}. {probe}")

# # 2. Load GPL4372_annotation.csv
# print("\n" + "=" * 80)
# print("LOADING GPL4372_ANNOTATION.CSV")
# print("=" * 80)

# annot_file = GPL_DIR / "GPL4372_annotation.csv"
# if not annot_file.exists():
#     print(f"[ERROR] {annot_file} not found!")
#     exit(1)

# print(f"Loading: {annot_file.name}")
# df = pd.read_csv(annot_file)
# print(f"Shape: {df.shape}")
# print(f"Columns: {df.columns.tolist()}")

# # 3. Show what columns we have
# print("\n" + "=" * 80)
# print("COLUMN PREVIEW")
# print("=" * 80)
# for col in df.columns[:5]:
#     print(f"\nColumn: {col}")
#     print(f"  Sample values: {df[col].head(3).tolist()}")

# # 4. Search for our probes in the ID column
# print("\n" + "=" * 80)
# print("SEARCHING FOR PROBES")
# print("=" * 80)

# # Convert ID column to string for matching
# df["ID_str"] = df["ID"].astype(str).str.strip()

# # Search each probe
# probe_to_gene = {}

# for probe in top_probes:
#     probe_str = str(probe).strip()

#     # Try exact match
#     matched = df[df["ID_str"] == probe_str]

#     if len(matched) == 0:
#         # Try partial match (sometimes probes have leading/trailing characters)
#         matched = df[df["ID_str"].str.contains(probe_str, na=False)]

#     if len(matched) > 0:
#         # Get the gene symbol
#         gene_symbol = matched.iloc[0]["Gene symbol"]
#         if pd.isna(gene_symbol) or gene_symbol == "":
#             gene_symbol = "UNMAPPED"
#         probe_to_gene[probe] = gene_symbol
#         print(f"  {probe} -> {gene_symbol}")
#     else:
#         probe_to_gene[probe] = "UNMAPPED"
#         print(f"  {probe} -> NOT FOUND")

# # 5. Check if any probes were found
# found_probes = [p for p, g in probe_to_gene.items() if g != "UNMAPPED"]
# print(f"\nFound {len(found_probes)} out of {len(top_probes)} probes")

# # 6. If probes are not found, let's look at the actual ID values in the file
# if len(found_probes) == 0:
#     print("\n" + "=" * 80)
#     print("DEBUG: CHECKING ACTUAL ID VALUES")
#     print("=" * 80)
#     print(f"First 10 IDs in the annotation file:")
#     for i, val in enumerate(df["ID"].head(10), 1):
#         print(f"  {i}. {val} (type: {type(val)})")

#     print(f"\nOur probes:")
#     for probe in top_probes:
#         print(f"  {probe} (type: {type(probe)})")

#     print("\nLooking for pattern matches...")
#     # Try to find similar IDs
#     for probe in top_probes:
#         # Search for IDs that start with the same pattern
#         pattern = probe[:8]  # First 8 digits
#         matches = df[df["ID_str"].str.startswith(pattern, na=False)]
#         if len(matches) > 0:
#             print(f"  Probes starting with {pattern}: {matches['ID'].head(3).tolist()}")

# # 7. Update Borda results with gene symbols
# print("\n" + "=" * 80)
# print("UPDATING BORDA RESULTS")
# print("=" * 80)

# borda_df = pd.read_csv(BORDA_DIR / "borda_count_results.csv")
# borda_df["Gene_Symbol"] = borda_df["Gene"].astype(str).map(probe_to_gene)
# borda_df = borda_df[["Gene_Symbol", "Gene", "Borda_Score"]]

# # Save
# borda_df.to_csv(OUTPUT_DIR / "borda_count_results_final.csv", index=False)
# top10 = borda_df.head(10)
# top10.to_csv(OUTPUT_DIR / "top10_genes_final.csv", index=False)

# print(f"[OK] Saved to: {OUTPUT_DIR}")

# # 8. Final summary
# print("\n" + "=" * 80)
# print("FINAL TOP 10 GENES")
# print("=" * 80)

# known_genes = {
#     "GFAP": "Astrocyte activation (neuroinflammation)",
#     "GAP43": "Neuronal growth/plasticity",
#     "SYT1": "Synaptic function",
#     "CALM1": "Calcium signaling",
#     "CXCR4": "Neuroinflammation",
#     "TGFB1": "Neuroinflammation",
#     "ITGB1": "Cell adhesion",
#     "VSNL1": "Calcium signaling",
#     "MDH1": "Energy metabolism",
#     "NDUFA4": "Mitochondrial function",
# }

# print("\nRank | Gene Symbol | Borda Score | Biological Function")
# print("-" * 80)

# for i, (idx, row) in enumerate(top10.iterrows(), 1):
#     gene = str(row["Gene_Symbol"])
#     score = float(row["Borda_Score"])

#     if gene in known_genes:
#         function = known_genes[gene]
#     elif gene != "UNMAPPED":
#         function = "Potential novel dementia-associated gene"
#     else:
#         function = "Could not map to gene symbol"

#     print(f"{i:2d}  | {gene:15s} | {score:8.2f} | {function}")

# # 9. Create report
# report_file = OUTPUT_DIR / "final_mapping_report.txt"
# with open(report_file, "w", encoding="utf-8") as f:
#     f.write("=" * 80 + "\n")
#     f.write("FINAL GENE MAPPING REPORT\n")
#     f.write("=" * 80 + "\n\n")

#     f.write(f"Total Probes: {len(top_probes)}\n")
#     f.write(f"Successfully Mapped: {len(found_probes)}\n")
#     f.write(f"Unmapped: {len(top_probes) - len(found_probes)}\n\n")

#     f.write("=" * 80 + "\n")
#     f.write("TOP 10 GENES\n")
#     f.write("=" * 80 + "\n\n")

#     for i, (idx, row) in enumerate(top10.iterrows(), 1):
#         gene = str(row["Gene_Symbol"])
#         probe = str(row["Gene"])
#         score = float(row["Borda_Score"])

#         f.write(f"{i:2d}. {gene}\n")
#         f.write(f"    Probe: {probe}\n")
#         f.write(f"    Score: {score:.2f}\n")
#         if gene in known_genes:
#             f.write(f"    Function: {known_genes[gene]}\n")
#         f.write("\n")

# print(f"\n[OK] Report saved: {report_file}")
# print("\n" + "=" * 80)
# print("COMPLETE!")
# print("=" * 80)


"""
FIXED: PROPER GENE MAPPING FROM ILLUMINA ANNOTATION
Using the correct columns from GPL4372_annotation.csv
"""

import pandas as pd
from pathlib import Path

PROJECT_DIR = Path(r"D:\Alzheimer")
GPL_DIR = PROJECT_DIR / "data" / "gpl"
BORDA_DIR = PROJECT_DIR / "outputs" / "10_borda_count_results"
OUTPUT_DIR = PROJECT_DIR / "outputs" / "final_gene_mapping"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("PROPER GENE MAPPING FROM ILLUMINA ANNOTATION")
print("=" * 80)

# 1. Load the annotation file
annot_file = GPL_DIR / "GPL4372_annotation.csv"
if not annot_file.exists():
    print(f"[ERROR] {annot_file} not found!")
    exit(1)

print(f"\nLoading: {annot_file.name}")
df = pd.read_csv(annot_file)
print(f"Shape: {df.shape}")
print(f"Columns: {df.columns.tolist()}")

# 2. Show the correct columns we need
print("\n" + "=" * 80)
print("RELEVANT COLUMNS")
print("=" * 80)
print(f"  Probe ID column: 'ID'")
print(f"  Gene Symbol column: 'Gene symbol'")
print(f"  Gene Title column: 'Gene title'")

# 3. Load top probes
borda_file = BORDA_DIR / "top10_genes_borda.csv"
if not borda_file.exists():
    print(f"[ERROR] {borda_file} not found")
    exit(1)

top_probes_df = pd.read_csv(borda_file)
top_probes = top_probes_df["Gene"].astype(str).tolist()
print(f"\nTop probes to map: {top_probes}")

# 4. Create mapping dictionary
print("\n" + "=" * 80)
print("MAPPING PROBES TO GENES")
print("=" * 80)

# Convert ID column to string for matching
df["ID_str"] = df["ID"].astype(str).str.strip()

probe_to_gene = {}
probe_to_title = {}

for probe in top_probes:
    probe_str = str(probe).strip()

    # Try exact match
    matched = df[df["ID_str"] == probe_str]

    if len(matched) == 0:
        # Try to find if probe is substring of ID
        matched = df[df["ID_str"].str.contains(probe_str, na=False)]

    if len(matched) > 0:
        # Get gene symbol and title
        gene_symbol = str(matched.iloc[0]["Gene symbol"])
        gene_title = str(matched.iloc[0]["Gene title"])

        # Clean gene symbol
        if pd.isna(gene_symbol) or gene_symbol == "nan" or gene_symbol == "":
            gene_symbol = "UNKNOWN"

        # Clean gene title
        if pd.isna(gene_title) or gene_title == "nan":
            gene_title = "No description"

        probe_to_gene[probe] = gene_symbol
        probe_to_title[probe] = gene_title
        print(f"  {probe} -> {gene_symbol} ({gene_title[:50]}...)")
    else:
        probe_to_gene[probe] = "UNMAPPED"
        probe_to_title[probe] = "Not found"
        print(f"  {probe} -> NOT FOUND")

# 5. Check if any are still unmapped
unmapped = [p for p, g in probe_to_gene.items() if g == "UNMAPPED"]
print(f"\nUnmapped probes: {len(unmapped)}")

# 6. If unmapped, try alternative matching
if unmapped:
    print("\n" + "=" * 80)
    print("TRYING ALTERNATIVE MATCHING FOR UNMAPPED PROBES")
    print("=" * 80)

    for probe in unmapped:
        probe_str = str(probe).strip()

        # Try to match without the last digit (Illumina sometimes changes last digit)
        probe_base = probe_str[:-1]
        matched = df[df["ID_str"].str.startswith(probe_base, na=False)]

        if len(matched) > 0:
            gene_symbol = str(matched.iloc[0]["Gene symbol"])
            gene_title = str(matched.iloc[0]["Gene title"])

            if not pd.isna(gene_symbol) and gene_symbol != "nan":
                probe_to_gene[probe] = gene_symbol
                probe_to_title[probe] = gene_title
                print(f"  {probe} -> {gene_symbol} (matched by prefix)")
            else:
                # Try to match by looking at the ID pattern
                print(f"  {probe} -> No match found")

# 7. Load Borda results and update
print("\n" + "=" * 80)
print("UPDATING BORDA RESULTS")
print("=" * 80)

borda_df = pd.read_csv(BORDA_DIR / "borda_count_results.csv")

# Add gene symbol and title
borda_df["Gene_Symbol"] = borda_df["Gene"].astype(str).map(probe_to_gene)
borda_df["Gene_Title"] = borda_df["Gene"].astype(str).map(probe_to_title)

# Reorder columns
borda_df = borda_df[["Gene_Symbol", "Gene_Title", "Gene", "Borda_Score"]]

# Get top 10
top10 = borda_df.head(10)

# Save
top10.to_csv(OUTPUT_DIR / "top10_genes_with_names.csv", index=False)
borda_df.to_csv(OUTPUT_DIR / "all_genes_mapped.csv", index=False)

print(f"[OK] Saved to: {OUTPUT_DIR}")

# 8. Final summary with biological interpretation
print("\n" + "=" * 80)
print("FINAL TOP 10 GENES WITH BIOLOGICAL CONTEXT")
print("=" * 80)

# Known dementia genes and their functions
known_dementia_genes = {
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
    "FIS1": "Mitochondrial fission - Mitochondrial dynamics",
    "ZNF398": "Transcription factor - Zinc finger protein",
    "PDXP": "Pyridoxal phosphatase - Vitamin B6 metabolism",
    "KIAA1627": "Unknown function - Potential novel gene",
    "IFNA17": "Interferon alpha - Immune response",
    "PGAM1": "Glycolysis - Energy metabolism",
}

print("\nRank | Gene Symbol | Gene Title | Borda Score | Biological Function")
print("-" * 100)

for i, (idx, row) in enumerate(top10.iterrows(), 1):
    gene = str(row["Gene_Symbol"])
    title = (
        str(row["Gene_Title"])[:40] + "..."
        if len(str(row["Gene_Title"])) > 40
        else str(row["Gene_Title"])
    )
    score = float(row["Borda_Score"])

    if gene in known_dementia_genes:
        function = known_dementia_genes[gene]
    elif gene != "UNMAPPED" and gene != "UNKNOWN":
        function = "Potential novel dementia-associated gene"
    else:
        function = "Could not map to gene symbol"

    print(f"{i:2d}  | {gene:12s} | {title:30s} | {score:8.2f} | {function}")

# 9. Create final report
report_file = OUTPUT_DIR / "final_biological_report.txt"
with open(report_file, "w", encoding="utf-8") as f:
    f.write("=" * 80 + "\n")
    f.write("BIOLOGICAL REPORT: TOP 10 GENES FOR DEMENTIA\n")
    f.write("=" * 80 + "\n\n")

    f.write(f"Analysis Date: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"Annotation File: {annot_file.name}\n\n")

    f.write("=" * 80 + "\n")
    f.write("TOP 10 GENES WITH BIOLOGICAL CONTEXT\n")
    f.write("=" * 80 + "\n\n")

    for i, (idx, row) in enumerate(top10.iterrows(), 1):
        gene = str(row["Gene_Symbol"])
        title = str(row["Gene_Title"])
        probe = str(row["Gene"])
        score = float(row["Borda_Score"])

        f.write(f"{i:2d}. GENE: {gene}\n")
        f.write(f"    Probe ID: {probe}\n")
        f.write(f"    Gene Title: {title}\n")
        f.write(f"    Borda Score: {score:.2f}\n")

        if gene in known_dementia_genes:
            f.write(f"    Biological Function: {known_dementia_genes[gene]}\n")
        elif gene != "UNMAPPED" and gene != "UNKNOWN":
            f.write(
                f"    Biological Function: This gene is consistently ranked across multiple ML models.\n"
            )
            f.write(
                f"    It may represent a novel biomarker for dementia that requires further validation.\n"
            )
        else:
            f.write(
                f"    Biological Function: Could not be mapped to a known gene symbol.\n"
            )
        f.write("\n")

    f.write("=" * 80 + "\n")
    f.write("BIOLOGICAL PATHWAYS REPRESENTED\n")
    f.write("=" * 80 + "\n\n")

    pathways = set()
    for gene in top10["Gene_Symbol"]:
        if gene in known_dementia_genes:
            func = known_dementia_genes[gene]
            if "neuroinflammation" in func.lower():
                pathways.add("Neuroinflammation")
            elif "synaptic" in func.lower() or "neuronal" in func.lower():
                pathways.add("Synaptic/Neuronal function")
            elif "calcium" in func.lower():
                pathways.add("Calcium signaling")
            elif (
                "energy" in func.lower()
                or "metabolism" in func.lower()
                or "mitochondrial" in func.lower()
            ):
                pathways.add("Energy metabolism")
            elif "apoptosis" in func.lower():
                pathways.add("Cell death/Apoptosis")
            elif "immune" in func.lower() or "interferon" in func.lower():
                pathways.add("Immune response")

    for pathway in sorted(pathways):
        f.write(f"  - {pathway}\n")

    f.write("\n" + "=" * 80 + "\n")
    f.write("RECOMMENDATIONS\n")
    f.write("=" * 80 + "\n\n")

    f.write("1. Validate these genes in independent datasets\n")
    f.write("2. Perform functional enrichment analysis\n")
    f.write("3. Investigate protein-protein interactions\n")
    f.write("4. Consider these as potential biomarkers\n")

print(f"\n[OK] Biological report saved: {report_file}")

print("\n" + "=" * 80)
print("ANALYSIS COMPLETE!")
print("=" * 80)
