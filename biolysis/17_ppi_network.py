# =============================================================
# Script: biolysis/17_functional_enrichment_validated.py
# Purpose: Enrichment of 12 validated candidates via Enrichr
# Output: outputs/17_enrichment_validated.csv
#         outputs/plots/17_enrichment_bar.png
# =============================================================

import pandas as pd, numpy as np
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import gseapy as gp
except ImportError:
    import subprocess, sys

    subprocess.check_call([sys.executable, "-m", "pip", "install", "gseapy"])
    import gseapy as gp

SCRIPT_DIR = Path(__file__).resolve().parent
OUT_DIR = SCRIPT_DIR / "outputs"
PLOT_DIR = OUT_DIR / "plots"

validated = [
    "CKMT1A",
    "KLHL21",
    "MID1",
    "OPTN",
    "EGR1",
    "AKAP13",
    "SLC25A33",
    "FAM63A",
    "SRRM2",
    "NSUN6",
    "CASP6",
    "PLGLB1",
]
print(f"Running enrichment for {len(validated)} validated genes...")

# ---------- Enrichr via gseapy ----------
databases = ["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_2022"]

all_results = []
for db in databases:
    print(f"  Querying {db}...")
    enr = gp.enrichr(gene_list=validated, gene_sets=db, organism="human", outdir=None)
    res = enr.results.copy()
    res["database"] = db
    all_results.append(res)

combined = pd.concat(all_results, ignore_index=True)
combined = combined.sort_values("Adjusted P-value")
combined = combined[combined["Adjusted P-value"] < 0.05]
combined.to_csv(OUT_DIR / "17_enrichment_validated.csv", index=False)

print("\n=== TOP ENRICHED TERMS (adj.P < 0.05) ===")
if len(combined) == 0:
    print("  No significant enrichment at adj.P < 0.05.")
    print("  This is common for small gene lists (n=12).")
    print("  Relaxing to nominal p < 0.05 for display.")
    # Re-query without filter for display
    combined_display = pd.concat(all_results, ignore_index=True)
    combined_display = combined_display.sort_values("P-value").head(15)
    print(
        combined_display[["Term", "P-value", "Adjusted P-value", "database"]].to_string(
            index=False
        )
    )
else:
    print(
        combined[["Term", "P-value", "Adjusted P-value", "database"]]
        .head(15)
        .to_string(index=False)
    )

# ---------- Bar plot (top 10 by -log10 adj.P) ----------
plot_df = combined.copy()
if len(plot_df) == 0:
    # fall back to nominal p
    plot_df = pd.concat(all_results, ignore_index=True)
    plot_df["score"] = -np.log10(plot_df["P-value"])
    plot_df = plot_df.sort_values("score", ascending=False).head(10)
else:
    plot_df["score"] = -np.log10(plot_df["Adjusted P-value"])
    plot_df = plot_df.sort_values("score", ascending=False).head(10)

if len(plot_df) > 0:
    plot_df["Term"] = plot_df["Term"].str.slice(0, 55)
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.barh(plot_df["Term"][::-1], plot_df["score"][::-1], color="#d73027")
    ax.set_xlabel("-log10(adj.P)" if len(combined) else "-log10(P)")
    ax.set_title("Functional enrichment of 12 validated AD candidates")
    plt.tight_layout()
    plt.savefig(PLOT_DIR / "17_enrichment_bar.png", dpi=150)
    plt.close()
    print("\n  saved: 17_enrichment_bar.png")
else:
    print("\n  No enrichment results to plot.")

print("\nSaved:")
for f in ["17_enrichment_validated.csv", "plots/17_enrichment_bar.png"]:
    print(f"  {f:<40} exists={(OUT_DIR / f).exists()}")
