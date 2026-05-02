import sys
import re
import pandas as pd
from pathlib import Path
from typing import NamedTuple, List, Optional, Iterator, Tuple

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
}


class Residue(NamedTuple):
    res3:    str
    chain:   str
    resnum:  int
    idx:     int
    ss_code: str
    ss_name: str
    phi:     float
    psi:     float
    area:    float


def parse_asg_line(line: str) -> Optional[Residue]:
    tokens = line.split()
    if len(tokens) < 10:
        return None
    m = re.match(r"\d+", tokens[3])
    if not m:
        return None
    try:
        return Residue(
            res3    = tokens[1],
            chain   = tokens[2],
            resnum  = int(m.group()),
            idx     = int(tokens[4]),
            ss_code = tokens[5],
            ss_name = tokens[6],
            phi     = float(tokens[7]),
            psi     = float(tokens[8]),
            area    = float(tokens[9])
        )
    except ValueError:
        return None


def read_residues(filepath: Path) -> List[Residue]:
    lines = filepath.read_text().splitlines()
    return [r for r in (parse_asg_line(l) for l in lines if l.startswith("ASG")) if r is not None]


def triplet_windows(
    residues: List[Residue],
    target: str
) -> Iterator[Tuple[Residue, Residue, Residue]]:
    for prev, center, nxt in zip(residues, residues[1:], residues[2:]):
        if center.res3 == target:
            yield prev, center, nxt


def build_rows(residues: List[Residue], target: str, pdb_id: str) -> list:
    rows = []
    for prev, center, nxt in triplet_windows(residues, target):
        seq    = "".join(THREE_TO_ONE.get(r.res3, "X") for r in (prev, center, nxt))
        ss_tri = prev.ss_code + center.ss_code + nxt.ss_code
        pos    = (
            f"{center.chain}:{prev.resnum},"
            f"{center.chain}:{center.resnum},"
            f"{center.chain}:{nxt.resnum}"
        )
        for r in (prev, center, nxt):
            rows.append([
                r.res3, r.chain, r.resnum, r.idx,
                r.ss_code, r.ss_name, r.phi, r.psi, r.area,
                THREE_TO_ONE.get(r.res3, "X"), seq, ss_tri, pdb_id, pos
            ])
    return rows


ss_file   = Path(sys.argv[1])
out_file  = Path(sys.argv[2])
target_aa = sys.argv[3]

pdb_id   = ss_file.name.split(".")[0]
residues = read_residues(ss_file)
rows     = build_rows(residues, target_aa, pdb_id)

out_file.parent.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows).to_csv(out_file, sep="\t", index=False, header=False)
