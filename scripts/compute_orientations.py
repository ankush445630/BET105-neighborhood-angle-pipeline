import sys
import gzip
import numpy as np
import pandas as pd
from pathlib import Path
from collections import namedtuple
from Bio.PDB import PDBParser
from tqdm import tqdm

triplet_dir = Path(sys.argv[1])
output_path = Path(sys.argv[2])
target_aa   = sys.argv[3]
pdb_dir     = Path(sys.argv[4]) if len(sys.argv) > 4 else Path("pdb_files")

BULK_MAP = {
    "K": "Large",        "R": "Bulky",        "D": "Intermediate", "E": "Large",
    "G": "Tiny",         "A": "Tiny",         "V": "Small",        "L": "Intermediate",
    "I": "Intermediate", "M": "Large",        "P": "Small",        "S": "Small",
    "T": "Small",        "N": "Intermediate", "Q": "Large",        "C": "Small",
    "F": "Bulky",        "Y": "Bulky",        "W": "Bulky",        "H": "Large"
}

AngleRecord = namedtuple("AngleRecord", ["pdb", "left_aa", "size_class", "angle"])


def signed_angle(v1, v2, axis):
    v1   = v1   / np.linalg.norm(v1)
    v2   = v2   / np.linalg.norm(v2)
    axis = axis / np.linalg.norm(axis)
    return np.degrees(np.arctan2(np.dot(np.cross(v1, v2), axis), np.dot(v1, v2)))


def load_structure(pdb_id: str):
    gz_path = pdb_dir / f"{pdb_id}.pdb.gz"
    if not gz_path.exists():
        return None
    with gzip.open(gz_path, "rt") as fh:
        return PDBParser(QUIET=True).get_structure(pdb_id, fh)


def find_res(structure, chain_id: str, resnum: int):
    try:
        for model in structure:
            for res in model[chain_id]:
                if res.id[1] == resnum:
                    return res
    except Exception:
        return None
    return None


def ca_coord(res):
    return res["CA"].get_coord() if res and "CA" in res else None


def sc_centroid(res):
    backbone = {"N", "CA", "C", "O"}
    coords = [a.get_coord() for a in res if a.get_name() not in backbone]
    return np.mean(coords, axis=0) if coords else None


records = []

for tsv_path in tqdm(sorted(triplet_dir.glob("*.tsv")), desc="Computing orientations"):
    if tsv_path.stat().st_size == 0:
        continue
    try:
        df = pd.read_csv(tsv_path, sep="\t", header=None)
    except Exception:
        continue
    if df.empty:
        continue

    pdb_id    = df.iloc[0, 12]
    structure = load_structure(pdb_id)
    if structure is None:
        continue

    for i in range(0, len(df) - 2, 3):
        try:
            pr, cr, nr = df.iloc[i], df.iloc[i + 1], df.iloc[i + 2]
        except IndexError:
            continue

        if cr[0] != target_aa or cr[11] != "HHH":
            continue

        chain  = cr[1]
        r_prev = find_res(structure, chain, int(pr[2]))
        r_cent = find_res(structure, chain, int(cr[2]))
        r_next = find_res(structure, chain, int(nr[2]))

        if not all([r_prev, r_cent, r_next]):
            continue

        ca_p, ca_c = ca_coord(r_prev), ca_coord(r_cent)
        sc_p, sc_c = sc_centroid(r_prev), sc_centroid(r_cent)

        if any(x is None for x in [ca_p, ca_c, sc_p, sc_c]):
            continue

        axis = ca_c - ca_p
        if np.linalg.norm(axis) == 0:
            continue

        try:
            ang = signed_angle(sc_p - ca_p, sc_c - ca_c, axis)
        except Exception:
            continue

        aa1  = pr[9]
        bulk = BULK_MAP.get(aa1, "Unknown")
        if bulk != "Unknown":
            records.append(AngleRecord(pdb_id, aa1, bulk, ang))

output_path.parent.mkdir(parents=True, exist_ok=True)
pd.DataFrame(records).to_csv(output_path, sep="\t", index=False)
print(f"Saved: {output_path}  |  Total angles: {len(records)}")
