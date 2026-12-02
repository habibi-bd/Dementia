import pandas as pd
import os

files = {
    "TF (ENCODE)": "data/network_tf_encode.csv",
    "miRNA (miRTarBase)": "data/network_mir_mirtarbase.csv",
    "Hippocampus PPI": "data/network_hippocampus_ppi.csv",
}

for name, path in files.items():
    print(f"\n{'='*50}")
    print(f"TOP REGULATORS: {name}")
    print(f"{'='*50}")

    if not os.path.exists(path):
        print(f"❌ File not found: {path}")
        continue

    try:
        df = pd.read_csv(path)

        # Combine both columns to count how many connections each node has
        all_nodes = pd.concat([df["Name1"], df["Name2"]])
        degree_counts = all_nodes.value_counts().reset_index()
        degree_counts.columns = ["Node", "Degree"]

        # Print top 10
        print(degree_counts.head(10).to_string(index=False))

    except Exception as e:
        print(f"Error reading {path}: {e}")
