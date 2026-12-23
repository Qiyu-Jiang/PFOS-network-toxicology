# -*- coding: utf-8 -*-
"""In-place, symmetry-corrected heavy-atom RMSD (no superposition): enumerate symmetry-equivalent
atom mappings via GetSubstructMatches(uniquify=False) and take the minimum in the docking frame."""
import os
import numpy as np
from rdkit import Chem

B = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
W = os.path.join(B, "docking_redo2")
T2E = {"A": "C", "OA": "O", "NA": "N", "HD": "H", "SA": "S", "C": "C", "N": "N", "O": "O", "S": "S",
       "F": "F", "P": "P", "Cl": "Cl", "Zn": "Zn", "Fe": "Fe"}


def pose_mol(pdbqt, model=1):
    """build an RDKit mol (heavy atoms) from one MODEL of a pdbqt pose, keep coordinates."""
    lines, cur = [], None
    for l in open(pdbqt):
        if l.startswith("MODEL"): cur = int(l.split()[1]); continue
        if l.startswith("ENDMDL"): continue
        if l.startswith(("ATOM", "HETATM")) and cur == model:
            t = (l[76:78].strip() or l.split()[-1])
            if t in ("H", "HD"): continue
            lines.append(l[:66].rstrip("\n").ljust(66) + "          " + T2E.get(t, "C"))
    tmp = os.path.join(W, "_tmp_pose_inplace.pdb")
    open(tmp, "w").write("\n".join(lines) + "\nEND\n")
    return Chem.MolFromPDBFile(tmp, removeHs=True, sanitize=True), tmp


def crys_mol(pdb, resname):
    lines = [l[:66].rstrip("\n").ljust(66) + "          " + (l[76:78].strip() or l.split()[-1])
             for l in open(pdb) if l.startswith("HETATM") and l[17:20].strip() == resname]
    tmp = os.path.join(W, f"_tmp_crys_{resname}.pdb")
    open(tmp, "w").write("\n".join(lines) + "\nEND\n")
    return Chem.MolFromPDBFile(tmp, removeHs=True, sanitize=True)


def inplace_rmsd(pose, crys):
    P = pose.GetConformer().GetPositions(); C = crys.GetConformer().GetPositions()
    matches = pose.GetSubstructMatches(crys, uniquify=False, maxMatches=200000)
    best, n = None, len(matches)
    for m in matches:
        d = P[list(m)] - C
        r = float(np.sqrt((d ** 2).sum(1).mean()))
        if best is None or r < best: best = r
    return best, n


crys_lpr = crys_mol(os.path.join(B, "1O86.pdb"), "LPR")
crys_eal = crys_mol(os.path.join(B, "2X90.pdb"), "EAL")
print("crystal mols:", crys_lpr.GetNumAtoms(), crys_eal.GetNumAtoms())

tests = [
    ("lisinopril_flex", "out_lisinopril_flex_rigid2_s%d.pdbqt", crys_lpr, (42, 123, 2024)),
    ("enalaprilat_flex", "out_enalaprilat_s%d.pdbqt", crys_eal, (42, 123, 2024)),
    ("enalaprilat_rigid", "out_enalaprilat_rigid_s%d.pdbqt", crys_eal, (42, 123, 2024)),
    ("lisinopril_rigid", "out_lisinopril_rigid_h.pdbqt", crys_lpr, (None,)),
]
for tag, pat, cm, seeds in tests:
    for s in seeds:
        f = os.path.join(W, pat % s if s is not None else pat)
        if not os.path.exists(f):
            print(tag, s, "missing"); continue
        pm, _ = pose_mol(f)
        if pm is None:
            print(tag, s, "parse fail"); continue
        r, n = inplace_rmsd(pm, cm)
        print("%-20s %-5s in-place symmetry-corrected RMSD = %.3f A  (n_matches=%d)" % (tag, s, r, n), flush=True)
