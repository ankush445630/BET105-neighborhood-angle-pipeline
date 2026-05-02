configfile: "config.yaml"

import glob
import os
import subprocess
from pathlib import Path

RESIDUE    = config["target_aa"]
PDB_FILES  = os.environ.get("PDB_FILES", "pdb_files")
STRUCT_IDS = [
    Path(f).name.replace(".ss.out", "")
    for f in glob.glob("secondary_structure/*.ss.out")
]

rule all:
    input:
        "final_output/angles.tsv"

rule compute_angles:
    input:
        expand("triplet_tables/triplet_for_{aa}_in_{pdb}.tsv", pdb=STRUCT_IDS, aa=[RESIDUE])
    output:
        "final_output/angles.tsv"
    params:
        aa      = RESIDUE,
        pdb_dir = PDB_FILES
    run:
        subprocess.run(
            [
                "python", "scripts/compute_orientations.py",
                "triplet_tables",
                str(output[0]),
                params.aa,
                params.pdb_dir
            ],
            check=True
        )
