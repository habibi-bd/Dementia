"""
SETUP PROJECT STRUCTURE
Run this first to create all necessary directories
"""

import os
from pathlib import Path

# Define base paths
BASE = Path(r"D:\Alzheimer")
SRC = BASE / "src"
OUTPUTS = BASE / "outputs"
DATA = BASE / "data"

# Subdirectories for outputs
OUTPUT_SUBDIRS = [
    "01_data_exploration",
    "02_annotations",
    "03_parsed_matrices",
    "04_gene_expression",
    "05_differential_expression",
    "06_ml_analysis",
    "07_visualization",
]

# Create directories
print("=" * 60)
print("SETTING UP PROJECT STRUCTURE")
print("=" * 60)

# Create src directory
SRC.mkdir(exist_ok=True)
print(f"✅ Created: {SRC}")

# Create outputs directories
for subdir in OUTPUT_SUBDIRS:
    dir_path = OUTPUTS / subdir
    dir_path.mkdir(parents=True, exist_ok=True)
    print(f"✅ Created: {dir_path}")

# Create __init__.py in src
init_file = SRC / "__init__.py"
init_file.touch(exist_ok=True)
print(f"✅ Created: {init_file}")

# Create requirements.txt
requirements = """# Core data processing
numpy>=1.21.0
pandas>=1.3.0
scipy>=1.7.0

# Visualization
matplotlib>=3.4.0
seaborn>=0.11.0

# Machine Learning
scikit-learn>=1.0.0

# Deep Learning
torch>=1.9.0

# GEO data handling
GEOparse>=1.2.0

# Progress bars
tqdm>=4.62.0

# Additional utilities
statsmodels>=0.12.0
"""
req_file = BASE / "requirements.txt"
with open(req_file, "w") as f:
    f.write(requirements)
print(f"✅ Created: {req_file}")

print("\n" + "=" * 60)
print("PROJECT SETUP COMPLETE!")
print("=" * 60)
print(f"\nProject structure created at: {BASE}")
print("\nNext steps:")
print("1. cd D:\\Alzheimer")
print("2. pip install -r requirements.txt")
print("3. python src/step01_explore_data.py")
