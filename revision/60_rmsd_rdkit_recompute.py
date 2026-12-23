# -*- coding: utf-8 -*-
"""Recompute symmetry-corrected heavy-atom RMSD with RDKit GetBestRMS; add enalaprilat rigid-body redock."""
import os, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolAlign

B = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
W = os.path.join(B, "docking_redo2")
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"


T2E = {"A":"C","OA":"O","NA":"N","HD":"H","SA":"S","C":"C","N":"N","O":"O","S":"S","F":"F","P":"P","Cl":"Cl","Zn":"Zn","Fe":"Fe"}

def pdbqt_to_pdb(pdbqt, out_pdb, model=1):
    lines = []
    for l in open(pdbqt):
        if l.startswith("MODEL"):
            cur = int(l.split()[1])
            continue
        if l.startswith("ENDMDL"):
            continue
        if l.startswith(("ATOM", "HETATM")) and cur == model:
            if (l[76:78].strip() or l.split()[-1]) in ("H", "HD"):
                continue
            lines.append(l[:66].rstrip("\n").ljust(66) + "          " + T2E.get((l[76:78].strip() or l.split()[-1]), "C"))
    open(out_pdb, "w").write("\n".join(lines) + "\nEND\n")


def crystal_lig(pdb, resname, out_pdb):
    lines = [l[:66].rstrip("\n").ljust(66) + "          " + (l[76:78].strip() or l.split()[-1])
             for l in open(pdb) if l.startswith("HETATM") and l[17:20].strip() == resname]
    open(out_pdb, "w").write("\n".join(lines) + "\nEND\n")
    return out_pdb


def rmsd(pose_pdb, crys_pdb):
    a = Chem.MolFromPDBFile(pose_pdb, removeHs=True, sanitize=False)
    b = Chem.MolFromPDBFile(crys_pdb, removeHs=True, sanitize=False)
    if a is None or b is None:
        return None
    try:
        return rdMolAlign.GetBestRMS(a, b)
    except Exception as e:
        return None


# crystal ligands
crys_lpr = crystal_lig(os.path.join(B, "1O86.pdb"), "LPR", os.path.join(W, "crys_LPR.pdb"))
crys_eal = crystal_lig(os.path.join(B, "2X90.pdb"), "EAL", os.path.join(W, "crys_EAL.pdb"))

print("=== flexible (RDKit GetBestRMS) ===")
for tag, pat in [("lisinopril_rigid2", "out_lisinopril_flex_rigid2_s%d.pdbqt"),
                 ("enalaprilat", "out_enalaprilat_s%d.pdbqt")]:
    for seed in (42, 123, 2024):
        f = os.path.join(W, pat % seed)
        if not os.path.exists(f): continue
        p = os.path.join(W, "tmp_pose.pdb"); pdbqt_to_pdb(f, p)
        r = rmsd(p, crys_lpr if "lisin" in tag else crys_eal)
        print(tag, seed, "GetBestRMS = %s" % (round(r, 3) if r else None), flush=True)

print("=== rigid lisinopril (recheck) ===")
for seed in (42,):
    f = os.path.join(W, "out_lisinopril_rigid_h.pdbqt")
    p = os.path.join(W, "tmp_pose.pdb"); pdbqt_to_pdb(f, p)
    print("lisinopril rigid", round(rmsd(p, crys_lpr), 3))

print("=== enalaprilat rigid-body redock ===")
# rigid pdbqt from crystal EAL (all atoms ROOT)
at = [l for l in open(crys_eal) if l.startswith(("ATOM", "HETATM"))]
# re-add AD types: element column from pdb line 76-78
rig = "ROOT\n" + "".join(l[:66].ljust(78) + (l[76:78].strip() or l.split()[-1]) + "\n" for l in at) + "ENDROOT\nTORSDOF 0\n"
rigf = os.path.join(W, "enalaprilat_rigid.pdbqt"); open(rigf, "w").write(rig)
C = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in at]); cen = C.mean(0).round(2)
for seed in (42, 123, 2024):
    out = os.path.join(W, f"out_enalaprilat_rigid_s{seed}.pdbqt")
    r = subprocess.run([VINA, "--receptor", os.path.join(W, "2X90_rec.pdbqt"), "--ligand", rigf,
                        "--center_x", str(cen[0]), "--center_y", str(cen[1]), "--center_z", str(cen[2]),
                        "--size_x", "22", "--size_y", "22", "--size_z", "22",
                        "--exhaustiveness", "32", "--num_modes", "10", "--seed", str(seed), "--out", out],
                       capture_output=True, text=True, timeout=3600)
    p = os.path.join(W, "tmp_pose.pdb"); pdbqt_to_pdb(out, p)
    print("enalaprilat rigid", seed, round(rmsd(p, crys_eal), 3), flush=True)
