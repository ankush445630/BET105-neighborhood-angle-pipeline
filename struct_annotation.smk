import os
import glob
import subprocess
from pathlib import Path

STRIDE_BIN = os.environ.get("STRIDE_BIN", "stride")
PDB_FILES  = os.environ.get("PDB_FILES", "pdb_files")

STRUCT_IDS = [
    Path(f).name.replace(".pdb.gz", "")
    for f in glob.glob(f"{PDB_FILES}/*.pdb.gz")
]

rule all:
    input:
        expand("secondary_structure/{pdb}.ss.out", pdb=STRUCT_IDS)

rule decompress_pdb:
    input:
        gz = f"{PDB_FILES}/{{pdb}}.pdb.gz"
    output:
        flat = temp("temp_structures/{pdb}.pdb")
    shell:
        "zcat {input.gz} > {output.flat}"

rule stride_annotate:
    input:
        flat = "temp_structures/{pdb}.pdb"
    output:
        ssout = "secondary_structure/{pdb}.ss.out"
    run:
        result = subprocess.run(
            [STRIDE_BIN, input.flat],
            capture_output=True,
            text=True
        )
        Path(output.ssout).parent.mkdir(parents=True, exist_ok=True)
        Path(output.ssout).write_text(result.stdout)
