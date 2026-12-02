#!/bin/bash
set -e

if [ "$#" -lt 1 ]; then
    echo "Usage: ./master_pipeline.sh <PDB1> [PDB2] ..."
    echo "Example: ./master_pipeline.sh 1UBQ.pdb 9YUF.pdb"
    exit 1
fi

ROOT_DIR="$(pwd)"
NAMES=()

# 1. Run MD for each uploaded PDB inside simulations/
for pdb in "$@"; do
    PDB_PATH="$(realpath "$pdb")"
    BASE="$(basename "$pdb" .pdb)"
    NAMES+=("$BASE")

    echo ">>> [1/4] Running MD Simulation for $BASE..."
    (
        cd "$ROOT_DIR/simulations"
        "$ROOT_DIR/scripts/run_md.sh" "$PDB_PATH" A
    )
done

# 2. Run all comparative graphical & numerical analyses inside simulations/, save to results/
cd "$ROOT_DIR/simulations"

echo ">>> [2/4] Generating Comparative Plots..."
"$ROOT_DIR/scripts/plot_compare.sh" "${NAMES[@]}"

echo ">>> [3/4] Generating Numerical Summary CSV..."
"$ROOT_DIR/scripts/compare_numbers.sh" "${NAMES[@]}"

echo ">>> [4/4] Generating Advanced Analysis (H-Bonds, SASA, PCA)..."
"$ROOT_DIR/scripts/advanced_analysis.sh" "${NAMES[@]}"

# Move newly generated summary plots & CSVs to results/
mv -f *_comparison.png *_numerical_comparison.csv *_advanced_numbers.csv *_advanced_plot.png "$ROOT_DIR/results/" 2>/dev/null || true

echo "=== ALL ANALYSES COMPLETE! Check: $ROOT_DIR/results/ ==="
