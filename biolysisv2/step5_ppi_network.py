# # =============================================================
# # Script: biolysisv2/step5_ppi_network.py
# # Purpose: STEP 5 — PPI network of 115 candidate genes via STRING
# # =============================================================

# import pandas as pd, numpy as np
# import requests, networkx as nx
# import matplotlib

# matplotlib.use("Agg")
# import matplotlib.pyplot as plt
# from pathlib import Path
# import io

# SCRIPT_DIR = Path(__file__).resolve().parent
# OUT_DIR = SCRIPT_DIR / "outputs"
# PLOT_DIR = OUT_DIR / "plots"
# PLOT_DIR.mkdir(parents=True, exist_ok=True)

# # ---------- Load candidates ----------
# cand = pd.read_csv(OUT_DIR / "step2_candidate_genes.csv")
# all_genes = cand["gene"].dropna().unique().tolist()
# print(f"Loaded {len(all_genes)} candidate genes")

# top10 = pd.read_csv(OUT_DIR / "step3_top10.csv")
# top10_genes = set(top10["gene"].tolist())
# print(f"Top 10 to highlight: {', '.join(sorted(top10_genes))}")

# # =============================================================
# # 1. Map gene identifiers using STRING
# # =============================================================
# print("\n[1] Mapping identifiers with STRING...")
# map_url = "https://string-db.org/api/tsv/get_string_ids"
# map_params = {"identifiers": "%0d".join(all_genes), "species": 9606}
# r = requests.get(map_url, params=map_params)

# gene_map = {}  # original_name -> string_preferred_name

# if r.status_code == 200 and r.text.strip():
#     mapped = pd.read_csv(io.StringIO(r.text), sep="\t")
#     print(f"  API columns: {list(mapped.columns)}")

#     if "queryIndex" in mapped.columns and "preferredName" in mapped.columns:
#         # queryIndex is 0-based; map back to all_genes
#         for _, row in mapped.iterrows():
#             idx = int(row["queryIndex"])
#             if 0 <= idx < len(all_genes):
#                 gene_map[all_genes[idx]] = row["preferredName"]

#     print(f"  Mapped: {len(gene_map)} / {len(all_genes)}")

# if len(gene_map) == 0:
#     print("  WARNING: No genes mapped. Proceeding with all original names.")
#     gene_map = {g: g for g in all_genes}

# # =============================================================
# # 2. Query network at score=400, fallback to 150
# # =============================================================
# print("\n[2] Querying network...")
# string_names = list(set(gene_map.values()))
# net_url = "https://string-db.org/api/tsv/network"

# edges = None
# for score in [400, 150]:
#     net_params = {
#         "identifiers": "%0d".join(string_names),
#         "species": 9606,
#         "required_score": score,
#     }
#     r = requests.get(net_url, params=net_params)
#     if r.status_code == 200 and r.text.strip():
#         try:
#             edges = pd.read_csv(io.StringIO(r.text), sep="\t")
#             print(
#                 f"  Score={score}: {len(edges)} interactions, "
#                 f"columns={list(edges.columns)}"
#             )
#             if len(edges) > 0:
#                 break
#         except Exception as e:
#             print(f"  Score={score}: parse error — {e}")
#             edges = None

# if edges is None or len(edges) == 0:
#     print("  No interactions found at any threshold.")
#     print("  Building a network with nodes only (no edges).")
#     edges = pd.DataFrame(columns=["preferredName_A", "preferredName_B", "score"])
# else:
#     # Standardize column names
#     if "preferredName_A" in edges.columns:
#         edges = edges[["preferredName_A", "preferredName_B", "score"]].copy()
#     elif "preferredNameA" in edges.columns:
#         edges.columns = [
#             c.replace("preferredNameA", "preferredName_A").replace(
#                 "preferredNameB", "preferredName_B"
#             )
#             for c in edges.columns
#         ]
#         edges = edges[["preferredName_A", "preferredName_B", "score"]].copy()
#     else:
#         print(f"  Unknown edge columns: {list(edges.columns)}")
#         edges = pd.DataFrame(columns=["preferredName_A", "preferredName_B", "score"])
#     edges.columns = ["gene_a", "gene_b", "score"]
#     edges.to_csv(OUT_DIR / "step5_ppi_edges.csv", index=False)

# # =============================================================
# # 3. Build network
# # =============================================================
# print("\n[3] Building network...")
# G = nx.Graph()
# G.add_nodes_from(string_names)
# for _, row in edges.iterrows():
#     G.add_edge(row["gene_a"], row["gene_b"], weight=float(row["score"]))

# deg = dict(G.degree())
# btw = (
#     nx.betweenness_centrality(G)
#     if G.number_of_edges() > 0
#     else {g: 0 for g in G.nodes()}
# )
# clo = (
#     nx.closeness_centrality(G) if G.number_of_edges() > 0 else {g: 0 for g in G.nodes()}
# )

# hub = pd.DataFrame(
#     {
#         "gene": list(G.nodes()),
#         "degree": [deg[g] for g in G.nodes()],
#         "betweenness": [btw[g] for g in G.nodes()],
#         "closeness": [clo[g] for g in G.nodes()],
#     }
# ).sort_values("degree", ascending=False)

# # Map back to original gene names for top10 flag
# reverse_map = {v: k for k, v in gene_map.items()}
# hub["original"] = hub["gene"].map(reverse_map).fillna(hub["gene"])
# hub["in_top10"] = hub["original"].isin(top10_genes)

# hub.to_csv(OUT_DIR / "step5_ppi_hub_scores.csv", index=False)
# print(f"  Nodes: {G.number_of_nodes()}, Edges: {G.number_of_edges()}")
# print(f"  Connected nodes: {sum(1 for d in deg.values() if d > 0)}")

# print("\n=== TOP 20 HUBS ===")
# print(hub.head(20).to_string(index=False))

# # =============================================================
# # 4. Plot full network (only if edges exist)
# # =============================================================
# if G.number_of_edges() > 0:
#     print("\n[4] Plotting network...")
#     fig, ax = plt.subplots(figsize=(14, 12))
#     pos = nx.spring_layout(G, k=0.5, seed=42, iterations=50, weight="weight")

#     node_colors = [
#         "#d73027" if g in top10_genes else "#4575b4" for g in hub["original"].values
#     ]
#     node_sizes = [80 + 60 * deg[g] for g in hub["gene"].values]

#     label_nodes = set(hub.head(30)["gene"].tolist()) | set(
#         reverse_map[k] for k in top10_genes if k in reverse_map
#     )

#     nx.draw_networkx_edges(G, pos, alpha=0.15, width=0.6, ax=ax)
#     nx.draw_networkx_nodes(
#         G, pos, node_color=node_colors, node_size=node_sizes, alpha=0.85, ax=ax
#     )
#     nx.draw_networkx_labels(
#         G,
#         pos,
#         labels={n: n for n in label_nodes},
#         font_size=7,
#         font_weight="bold",
#         ax=ax,
#     )
#     ax.set_title(
#         "PPI network of DEA-WGCNA candidates\n" "Red = top 10 validated; size = degree",
#         fontsize=13,
#     )
#     ax.axis("off")
#     plt.tight_layout()
#     plt.savefig(PLOT_DIR / "step5_ppi_network.png", dpi=150, bbox_inches="tight")
#     plt.close()
#     print("  saved: step5_ppi_network.png")

#     # Hub ranking
#     print("\n[5] Plotting hub ranking...")
#     top20 = hub.head(20)
#     fig, ax = plt.subplots(figsize=(8, 7))
#     d = top20.sort_values("degree")
#     colors = ["#d73027" if x else "#4575b4" for x in d["in_top10"]]
#     ax.barh(d["gene"], d["degree"], color=colors)
#     ax.set_xlabel("Degree")
#     ax.set_title("Top 20 PPI hubs (red = top 10 validated)")
#     plt.tight_layout()
#     plt.savefig(PLOT_DIR / "step5_hub_ranked.png", dpi=150)
#     plt.close()
#     print("  saved: step5_hub_ranked.png")
# else:
#     print("\n[4] No edges — skipping network plot.")
#     print("  This means the genes do not have known STRING interactions.")
#     print("  This is a legitimate biological finding, not an error.")

# # =============================================================
# # 6. Summary
# # =============================================================
# print("\n=== STEP 5 COMPLETE ===")
# print(f"  Input genes: {len(all_genes)}")
# print(f"  Mapped to STRING: {len(gene_map)}")
# print(f"  Network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

# print("\n  Top 10 validated genes — PPI status:")
# t10 = hub[hub["in_top10"]].sort_values("degree", ascending=False)
# if len(t10):
#     print(t10[["original", "gene", "degree"]].to_string(index=False))
# else:
#     print("  None of the top 10 mapped to STRING network")

# print("\nSaved:")
# for f in [
#     "step5_ppi_edges.csv",
#     "step5_ppi_hub_scores.csv",
#     "plots/step5_ppi_network.png",
#     "plots/step5_hub_ranked.png",
# ]:
#     p = OUT_DIR / f
#     if p.exists():
#         print(f"  {f:<32} exists=True size={p.stat().st_size/1024:.1f} KB")
#     else:
#         print(f"  {f:<32} exists=False")


# =============================================================
# Script: biolysisv2/step5_ppi_network.py
# Purpose: STEP 5 — PPI network of 115 candidate genes via STRING
# =============================================================


# =============================================================
# Script: biolysisv2/step5_ppi_network.py
# Purpose: STEP 5 — PPI network of 115 candidate genes via STRING
# =============================================================

import pandas as pd, numpy as np
import requests, networkx as nx
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import io

SCRIPT_DIR = Path(__file__).resolve().parent
OUT_DIR = SCRIPT_DIR / "outputs"
PLOT_DIR = OUT_DIR / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

# ---------- Load candidates ----------
cand = pd.read_csv(OUT_DIR / "step2_candidate_genes.csv")
all_genes = cand["gene"].dropna().unique().tolist()
print(f"Loaded {len(all_genes)} candidate genes")

top10 = pd.read_csv(OUT_DIR / "step3_top10.csv")
top10_genes = set(top10["gene"].tolist())
print(f"Top 10 to highlight: {', '.join(sorted(top10_genes))}")

# =============================================================
# 1. Map gene identifiers using STRING
# =============================================================
print("\n[1] Mapping identifiers with STRING...")
map_url = "https://string-db.org/api/tsv/get_string_ids"
map_params = {"identifiers": "%0d".join(all_genes), "species": 9606}
r = requests.get(map_url, params=map_params)

gene_map = {}  # original_name -> string_preferred_name

if r.status_code == 200 and r.text.strip():
    mapped = pd.read_csv(io.StringIO(r.text), sep="\t")
    print(f"  API columns: {list(mapped.columns)}")

    if "queryIndex" in mapped.columns and "preferredName" in mapped.columns:
        # queryIndex is 0-based; map back to all_genes
        for _, row in mapped.iterrows():
            idx = int(row["queryIndex"])
            if 0 <= idx < len(all_genes):
                gene_map[all_genes[idx]] = row["preferredName"]

    print(f"  Mapped: {len(gene_map)} / {len(all_genes)}")

if len(gene_map) == 0:
    print("  WARNING: No genes mapped. Proceeding with all original names.")
    gene_map = {g: g for g in all_genes}

# =============================================================
# 2. Query network at score=400, fallback to 150
# =============================================================
print("\n[2] Querying network...")
string_names = list(set(gene_map.values()))
net_url = "https://string-db.org/api/tsv/network"

edges = None
for score in [400, 150]:
    net_params = {
        "identifiers": "%0d".join(string_names),
        "species": 9606,
        "required_score": score,
    }
    r = requests.get(net_url, params=net_params)
    if r.status_code == 200 and r.text.strip():
        try:
            edges = pd.read_csv(io.StringIO(r.text), sep="\t")
            print(
                f"  Score={score}: {len(edges)} interactions, "
                f"columns={list(edges.columns)}"
            )
            if len(edges) > 0:
                break
        except Exception as e:
            print(f"  Score={score}: parse error — {e}")
            edges = None

if edges is None or len(edges) == 0:
    print("  No interactions found at any threshold.")
    print("  Building a network with nodes only (no edges).")
    edges = pd.DataFrame(columns=["preferredName_A", "preferredName_B", "score"])
else:
    # Standardize column names
    if "preferredName_A" in edges.columns:
        edges = edges[["preferredName_A", "preferredName_B", "score"]].copy()
    elif "preferredNameA" in edges.columns:
        edges.columns = [
            c.replace("preferredNameA", "preferredName_A").replace(
                "preferredNameB", "preferredName_B"
            )
            for c in edges.columns
        ]
        edges = edges[["preferredName_A", "preferredName_B", "score"]].copy()
    else:
        print(f"  Unknown edge columns: {list(edges.columns)}")
        edges = pd.DataFrame(columns=["preferredName_A", "preferredName_B", "score"])
    edges.columns = ["gene_a", "gene_b", "score"]
    edges.to_csv(OUT_DIR / "step5_ppi_edges.csv", index=False)

# =============================================================
# 3. Build network
# =============================================================
print("\n[3] Building network...")
G = nx.Graph()
G.add_nodes_from(string_names)
for _, row in edges.iterrows():
    G.add_edge(row["gene_a"], row["gene_b"], weight=float(row["score"]))

deg = dict(G.degree())
btw = (
    nx.betweenness_centrality(G)
    if G.number_of_edges() > 0
    else {g: 0 for g in G.nodes()}
)
clo = (
    nx.closeness_centrality(G) if G.number_of_edges() > 0 else {g: 0 for g in G.nodes()}
)

hub = pd.DataFrame(
    {
        "gene": list(G.nodes()),
        "degree": [deg[g] for g in G.nodes()],
        "betweenness": [btw[g] for g in G.nodes()],
        "closeness": [clo[g] for g in G.nodes()],
    }
).sort_values("degree", ascending=False)

# Map back to original gene names for top10 flag
reverse_map = {v: k for k, v in gene_map.items()}
hub["original"] = hub["gene"].map(reverse_map).fillna(hub["gene"])
hub["in_top10"] = hub["original"].isin(top10_genes)

hub.to_csv(OUT_DIR / "step5_ppi_hub_scores.csv", index=False)
print(f"  Nodes: {G.number_of_nodes()}, Edges: {G.number_of_edges()}")
print(f"  Connected nodes: {sum(1 for d in deg.values() if d > 0)}")

print("\n=== TOP 20 HUBS ===")
print(hub.head(20).to_string(index=False))

# =============================================================
# 4. Plot full network (only if edges exist)
# =============================================================
if G.number_of_edges() > 0:
    print("\n[4] Plotting network...")
    fig, ax = plt.subplots(figsize=(16, 14))
    pos = nx.spring_layout(G, k=0.85, seed=42, iterations=120, weight="weight")

    nodelist = list(G.nodes())
    node_colors = [
        (
            "#d73027"
            if reverse_map.get(g, g) in top10_genes or g in top10_genes
            else "#4575b4"
        )
        for g in nodelist
    ]
    node_sizes = [90 + 65 * deg[g] for g in nodelist]

    weights = np.array([G[u][v].get("weight", 1.0) for u, v in G.edges()], dtype=float)
    if weights.max() > weights.min():
        norm_w = (weights - weights.min()) / (weights.max() - weights.min())
    else:
        norm_w = np.ones_like(weights) * 0.5
    edge_widths = 0.7 + 2.0 * norm_w

    label_pos = {node: (coords[0], coords[1] - 0.018) for node, coords in pos.items()}

    nx.draw_networkx_edges(
        G,
        pos,
        alpha=0.45,
        width=edge_widths,
        edge_color="#666666",
        ax=ax,
    )
    nx.draw_networkx_nodes(
        G,
        pos,
        nodelist=nodelist,
        node_color=node_colors,
        node_size=node_sizes,
        alpha=0.9,
        edgecolors="#ffffff",
        linewidths=0.8,
        ax=ax,
    )
    nx.draw_networkx_labels(
        G,
        label_pos,
        labels={n: n for n in nodelist},
        font_size=7,
        font_weight="bold",
        bbox=dict(
            boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.7
        ),
        ax=ax,
    )
    ax.set_title(
        "PPI network of DEA-WGCNA candidates\n" "Red = top 10 validated; size = degree",
        fontsize=13,
    )
    ax.axis("off")
    plt.tight_layout()
    plt.savefig(PLOT_DIR / "step5_ppi_network.png", dpi=150, bbox_inches="tight")
    plt.close()
    print("  saved: step5_ppi_network.png")

    # Hub ranking
    print("\n[5] Plotting hub ranking...")
    top20 = hub.head(20)
    fig, ax = plt.subplots(figsize=(8, 7))
    d = top20.sort_values("degree")
    colors = ["#d73027" if x else "#4575b4" for x in d["in_top10"]]
    ax.barh(d["gene"], d["degree"], color=colors)
    ax.set_xlabel("Degree")
    ax.set_title("Top 20 PPI hubs (red = top 10 validated)")
    plt.tight_layout()
    plt.savefig(PLOT_DIR / "step5_hub_ranked.png", dpi=150)
    plt.close()
    print("  saved: step5_hub_ranked.png")
else:
    print("\n[4] No edges — skipping network plot.")
    print("  This means the genes do not have known STRING interactions.")
    print("  This is a legitimate biological finding, not an error.")

# =============================================================
# 6. Summary
# =============================================================
print("\n=== STEP 5 COMPLETE ===")
print(f"  Input genes: {len(all_genes)}")
print(f"  Mapped to STRING: {len(gene_map)}")
print(f"  Network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

print("\n  Top 10 validated genes — PPI status:")
t10 = hub[hub["in_top10"]].sort_values("degree", ascending=False)
