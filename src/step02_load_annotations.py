"""
STEP 2: LOAD AND VERIFY GPL ANNOTATIONS
"""

import pandas as pd
import gzip
from pathlib import Path

BASE = Path(r"D:\Alzheimer")
GPL_DIR = BASE / "data" / "gpl"
OUTPUT_DIR = BASE / "outputs" / "02_annotations"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("=" * 80)
print("STEP 2: LOAD AND VERIFY GPL ANNOTATIONS")
print("=" * 80)

# Dataset to GPL mapping
GPL_MAPPING = {
    "GSE1297": "GPL96",
    "GSE4757": "GPL570",
    "GSE5281": "GPL570",
    "GSE6834": "GPL4757",
    "GSE15222": "GPL2700",
    "GSE16759": ["GPL570", "GPL8757"],
    "GSE28146": "GPL570",
    "GSE29378": "GPL6947",
    "GSE33000": "GPL4372",
    "GSE36980": "GPL6244",
    "GSE37263": "GPL5175",
    "GSE44770": "GPL4372",
}


def load_gpl_annotation(gpl_id):
    """Load a GPL annotation file"""
    print(f"\n  Loading {gpl_id}...")

    # Known annotation files
    annot_files = {
        "GPL96": ["GPL96_annotation.csv", "GPL96.txt", "GPL96.soft"],
        "GPL570": ["GPL570_annotation.csv", "GPL570.txt", "GPL570.soft"],
        "GPL2700": ["GPL2700.txt", "GPL2700.annot.gz"],
        "GPL4372": ["GPL4372_annotation.csv", "GPL4372.annot.gz"],
        "GPL4757": ["GPL4757.txt", "GPL4757.annot.gz"],
        "GPL5175": ["GPL5175.txt", "GPL5175.annot.gz"],
        "GPL6244": ["GPL6244_annotation.csv", "GPL6244.annot.gz"],
        "GPL6255": ["GPL6255.txt", "GPL6255.annot.gz"],
        "GPL6947": ["GPL6947_annotation.csv", "GPL6947.annot.gz"],
        "GPL8757": ["GPL8757.soft"],
    }

    if gpl_id not in annot_files:
        print(f"    ❌ No annotation files defined for {gpl_id}")
        return None

    for file_pattern in annot_files[gpl_id]:
        for gpl_file in GPL_DIR.glob(f"*{file_pattern}*"):
            try:
                print(f"    Found: {gpl_file.name}")

                if gpl_file.suffix == ".gz":
                    with gzip.open(gpl_file, "rt") as f:
                        # Try to read first few lines
                        lines = f.readlines()[:5]
                        print(f"    ✅ Successfully read .gz file")
                        return {"file": gpl_file.name, "type": "gz", "preview": lines}

                elif gpl_file.suffix == ".csv":
                    df = pd.read_csv(gpl_file, nrows=5)
                    print(f"    ✅ CSV file with {len(df.columns)} columns")
                    return {
                        "file": gpl_file.name,
                        "type": "csv",
                        "preview": df.head().to_string(),
                    }

                else:  # .txt or .soft
                    try:
                        df = pd.read_csv(gpl_file, sep="\t", nrows=5)
                        print(f"    ✅ TXT file with {len(df.columns)} columns")
                        return {
                            "file": gpl_file.name,
                            "type": "txt",
                            "preview": df.head().to_string(),
                        }
                    except:
                        df = pd.read_csv(gpl_file, sep=",", nrows=5)
                        print(
                            f"    ✅ TXT file (comma sep) with {len(df.columns)} columns"
                        )
                        return {
                            "file": gpl_file.name,
                            "type": "txt_comma",
                            "preview": df.head().to_string(),
                        }

            except Exception as e:
                print(f"    ❌ Error reading file: {e}")
                continue

    print(f"    ❌ No readable annotation file found")
    return None


# Load annotations
print("\nLoading annotations for all GPL platforms...")

all_gpls = set()
for gpl in GPL_MAPPING.values():
    if isinstance(gpl, list):
        all_gpls.update(gpl)
    else:
        all_gpls.add(gpl)

annotations = {}
for gpl_id in sorted(all_gpls):
    result = load_gpl_annotation(gpl_id)
    if result:
        annotations[gpl_id] = result

print("\n" + "=" * 80)
print("SUMMARY")
print("=" * 80)
print(f"  Total GPLs needed: {len(all_gpls)}")
print(f"  Successfully loaded: {len(annotations)}")
print(f"  Missing: {sorted(all_gpls - set(annotations.keys()))}")

# Save summary
summary_file = OUTPUT_DIR / "annotation_summary.csv"
summary_df = pd.DataFrame(
    [
        {"GPL": gpl, "File": info["file"], "Type": info["type"]}
        for gpl, info in annotations.items()
    ]
)
summary_df.to_csv(summary_file, index=False)
print(f"  ✅ Summary saved to: {summary_file}")

print("\n✅ STEP 2 COMPLETE!")
print("\nNext step: python src/step03_parse_matrices.py")
