# Arginine Rotamer Bias in Helical Segments

Computes a signed sidechain orientation angle for every Arginine inside an alpha-helix and tests whether neighbor bulk predicts its direction. Runs across ~50,000 PDB structures and outputs a density curve per bulk class.

---

## Pipeline Overview

| Step | Input | Output | Script |
|------|-------|--------|--------|
| 1 — Secondary structure | `pdb_files/*.pdb.gz` | `secondary_structure/*.ss.out` | `struct_annotation.smk` |
| 2 — Triplet extraction | `*.ss.out` | `triplet_tables/*.tsv` | `triplet_extraction.smk` |
| 3 — Angle computation | triplet TSVs + PDB coords | `final_output/angles.tsv` | `orientation_angles.smk` |
| 4 — Visualization | `angles.tsv` | `final_output/angle_plot.png` | `visualize_angles.R` |

---

## Setup & Run

Install Python dependencies:

```bash
pip install biopython numpy pandas tqdm snakemake
```

Install R dependencies:

```r
install.packages("ggplot2")
```

Run the full pipeline:

```bash
chmod +x start_pipeline.sh
./start_pipeline.sh [PDB_FILES_DIR] [STRIDE_BINARY]
```

Defaults: `pdb_files/` and `/usr/local/bin/stride`. To regenerate the plot without rerunning:

```bash
Rscript scripts/visualize_angles.R
```

---

## Script Reference

**`parse_ss_output.py`** — loads a STRIDE `.ss.out` file into `Residue` named tuples, then uses a `zip()`-based sliding window (`zip(residues, residues[1:], residues[2:])`) to yield every matching tripeptide center and writes a 14-column headerless TSV.

**`compute_orientations.py`** — iterates all TSV files in `triplet_tables/`, loads PDB structures via BioPython, and computes the signed 3D angle between consecutive CA→sidechain-centroid vectors along the helix axis. Results are stored as `AngleRecord` named tuples and written to `final_output/angles.tsv`.

**`visualize_angles.R`** — reads `final_output/angles.tsv`, normalises angles to [−180°, 180°] using base-R `within()`, and draws one density curve per bulk class using a warm yellow-to-amber palette.

---

## Residue Bulk Classes

| Class | Members |
|-------|---------|
| Tiny | G, A |
| Small | V, P, S, T, C |
| Intermediate | L, I, N, D |
| Large | K, M, Q, H, E |
| Bulky | R, F, Y, W |

---

## Result Files

`final_output/angles.tsv` — tab-separated, one row per qualifying tripeptide, columns: `pdb`, `left_aa`, `size_class`, `angle`.

`final_output/angle_plot.png` — density curves coloured from pale yellow (Tiny) to dark amber (Bulky).

---

## Requirements

- Python 3.10+: `biopython`, `numpy`, `pandas`, `tqdm`
- R: `ggplot2`
- STRIDE binary on PATH or passed as the second argument
- Snakemake >= 7.0
