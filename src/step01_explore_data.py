"""
STEP 1: DATA EXPLORATION
Inventory all files, check their sizes, and identify datasets
"""

import os
import pandas as pd
from pathlib import Path
from datetime import datetime

# Define paths
BASE = Path(r"D:\Alzheimer")
DATA = BASE / "data"
GPL_DIR = DATA / "gpl"
MATRIX_DIR = DATA / "matrix"
OUTPUT_DIR = BASE / "outputs" / "01_data_exploration"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

print("="*80)
print("STEP 1: DATA EXPLORATION")
print(f"Started at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
print("="*80)

# 1. Check directories
print("\n1. CHECKING DIRECTORIES")
print("-"*40)

directories = {
    'Base': DATA,
    'GPL': GPL_DIR,
    'Matrix': MATRIX_DIR
}

for name, path in directories.items():
    exists = path.exists()
    status = "✅ EXISTS" if exists else "❌ MISSING"
    print(f"  {name:8s} {status}: {path}")

# 2. List GPL files
print("\n2. GPL FILES INVENTORY")
print("-"*40)

gpl_files = []
if GPL_DIR.exists():
    for f in GPL_DIR.iterdir():
        if f.is_file():
            size_mb = f.stat().st_size / (1024 * 1024)
            gpl_files.append({
                'filename': f.name,
                'size_mb': round(size_mb, 2),
                'extension': f.suffix.lower()
            })
    
    gpl_files.sort(key=lambda x: x['size_mb'], reverse=True)
    print(f"  Total GPL files: {len(gpl_files)}")
    print(f"  Total size: {sum([f['size_mb'] for f in gpl_files]):.2f} MB")
    
    # Show all GPL files
    print("\n  GPL Files:")
    for i, f in enumerate(gpl_files, 1):
        print(f"    {i:2d}. {f['filename']:40s} {f['size_mb']:8.2f} MB")

# 3. List Matrix files
print("\n3. MATRIX FILES INVENTORY")
print("-"*40)

matrix_files = []
if MATRIX_DIR.exists():
    for f in MATRIX_DIR.iterdir():
        if f.is_file():
            size_mb = f.stat().st_size / (1024 * 1024)
            matrix_files.append({
                'filename': f.name,
                'size_mb': round(size_mb, 2),
                'is_gz': f.name.endswith('.gz')
            })
    
    matrix_files.sort(key=lambda x: x['size_mb'], reverse=True)
    print(f"  Total Matrix files: {len(matrix_files)}")
    print(f"  Total size: {sum([f['size_mb'] for f in matrix_files]):.2f} MB")
    print(f"  Compressed (.gz): {sum([1 for f in matrix_files if f['is_gz']])}")
    
    # Show matrix files
    print("\n  Matrix Files:")
    for i, f in enumerate(matrix_files, 1):
        gz = "(gzip)" if f['is_gz'] else ""
        print(f"    {i:2d}. {f['filename']:50s} {f['size_mb']:8.2f} MB {gz}")

# 4. Identify GSE datasets
print("\n4. IDENTIFYING GSE DATASETS")
print("-"*40)

gse_ids = set()
for f in matrix_files:
    if f['filename'].startswith('GSE'):
        parts = f['filename'].split('_')
        gse_id = parts[0]
        if gse_id.startswith('GSE'):
            gse_ids.add(gse_id)

print(f"  Found {len(gse_ids)} GSE datasets:")
for gse in sorted(gse_ids):
    # Count files for this GSE
    n_files = sum([1 for f in matrix_files if f['filename'].startswith(gse)])
    print(f"    {gse}: {n_files} file(s)")

# 5. Create summary report
print("\n5. CREATING SUMMARY REPORT")
print("-"*40)

# Create report dataframe
report_data = []
for gse in sorted(gse_ids):
    gse_files = [f for f in matrix_files if f['filename'].startswith(gse)]
    total_size = sum([f['size_mb'] for f in gse_files])
    report_data.append({
        'GSE_ID': gse,
        'Files': len(gse_files),
        'Size_MB': round(total_size, 2)
    })

report_df = pd.DataFrame(report_data)
report_file = OUTPUT_DIR / 'dataset_summary.csv'
report_df.to_csv(report_file, index=False)
print(f"  ✅ Summary saved to: {report_file}")

# 6. Save GPL file inventory
gpl_df = pd.DataFrame(gpl_files)
gpl_file = OUTPUT_DIR / 'gpl_inventory.csv'
gpl_df.to_csv(gpl_file, index=False)
print(f"  ✅ GPL inventory saved to: {gpl_file}")

# 7. Save Matrix file inventory
matrix_df = pd.DataFrame(matrix_files)
matrix_file = OUTPUT_DIR / 'matrix_inventory.csv'
matrix_df.to_csv(matrix_file, index=False)
print(f"  ✅ Matrix inventory saved to: {matrix_file}")

# 8. Print summary
print("\n" + "="*80)
print("SUMMARY")
print("="*80)
print(f"  GPL files:     {len(gpl_files)}")
print(f"  Matrix files:  {len(matrix_files)}")
print(f"  GSE datasets:  {len(gse_ids)}")
print(f"  Total size:    {sum([f['size_mb'] for f in gpl_files]) + sum([f['size_mb'] for f in matrix_files]):.2f} MB")
print(f"  Output saved:  {OUTPUT_DIR}")
print("="*80)

print("\n✅ STEP 1 COMPLETE!")
print("\nNext step: python src/step02_load_annotations.py")