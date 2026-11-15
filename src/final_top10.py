# Combine all three approaches
all_genes = {}

# Add scores from each approach
bio_genes = [
    "RAB3GAP2",
    "LRRC50",
    "NFAT5",
    "AMDHD1",
    "NKX6-2",
    "MGEA5",
    "SNAP25",
    "RGS4",
    "CALM1",
    "SERPINB6",
]

ml_genes = [
    "CA10",
    "LSM4",
    "PHYHD1",
    "GFAP",
    "DGKG",
    "DUSP4",
    "TSPAN7",
    "ITPKB",
    "MAST3",
    "TMEM158",
]

consensus_genes = [
    "ITPKB",
    "GFAP",
    "DUSP4",
    "DGKG",
    "DUSP6",
    "NPTX2",
    "BDNF",
    "EGR1",
    "GJA1",
    "PHYHD1",
]

# Score each gene
for gene in set(bio_genes + ml_genes + consensus_genes):
    score = 0
    if gene in bio_genes:
        score += 1
    if gene in ml_genes:
        score += 1
    if gene in consensus_genes:
        score += 1
    all_genes[gene] = score

# Top genes by score
top_genes = sorted(all_genes.items(), key=lambda x: x[1], reverse=True)

print("\n🔥 FINAL RANKING (Combined Score):")
for gene, score in top_genes[:10]:
    stars = "⭐" * score
    print(f"  {gene}: {score}/3 {stars}")
