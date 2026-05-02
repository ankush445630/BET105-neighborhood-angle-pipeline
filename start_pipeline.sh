#!/bin/bash
CORES=8
export PDB_FILES="${1:-pdb_files}"
export STRIDE_BIN="${2:-/usr/local/bin/stride}"

echo "[1/4] Secondary structure annotation"
snakemake -s struct_annotation.smk --cores $CORES --keep-going

echo "[2/4] Triplet extraction"
snakemake -s triplet_extraction.smk --cores $CORES --keep-going

echo "[3/4] Orientation angle computation"
snakemake -s orientation_angles.smk --cores $CORES --keep-going

echo "[4/4] Plotting"
Rscript scripts/visualize_angles.R

echo "Done. Output: final_output/angle_plot.png"
