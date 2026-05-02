import glob
import subprocess
from pathlib import Path

configfile: "config.yaml"

RESIDUE    = config["target_aa"]
STRUCT_IDS = [
    Path(f).name.replace(".ss.out", "")
    for f in glob.glob("secondary_structure/*.ss.out")
]

rule all:
    input:
        expand("triplet_tables/triplet_for_{aa}_in_{pdb}.tsv", pdb=STRUCT_IDS, aa=[RESIDUE])

rule extract_triplets:
    input:
        ssout = "secondary_structure/{pdb}.ss.out"
    output:
        tsv   = "triplet_tables/triplet_for_{aa}_in_{pdb}.tsv"
    params:
        aa = "{aa}"
    run:
        subprocess.run(
            [
                "python", "scripts/parse_ss_output.py",
                input.ssout,
                output.tsv,
                params.aa
            ],
            check=True
        )
