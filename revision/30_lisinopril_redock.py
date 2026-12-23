# -*- coding: utf-8 -*-
"""Redocking validation: lisinopril (NXA from 1O8A) rigid PDBQT -> dock into ACE (with Zn) -> RMSD vs crystal."""
import os, subprocess, numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
PDB = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O8A.pdb"

AD = {"C": "C", "N": "N", "O": "OA", "S": "SA", "F": "F"}
crys = []
lines = []
for l in open(PDB, encoding="utf-8", errors="ignore"):
    if l.startswith("HETATM") and l[17:20].strip() == "NXA":
        elem = l[76:78].strip() or l[12:16].strip()[0]
        lines.append(l.rstrip("\n")[:66].ljust(78) + AD.get(elem.upper(), "C"))
        crys.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
open(os.path.join(W, "lisinopril_rigid.pdbqt"), "w").write("ROOT\n" + "\n".join(lines) + "\nENDROOT\nTORSDOF 0\n")
print("NXA atoms:", len(lines))

out = os.path.join(W, "out_lisinopril_redock.pdbqt")
r = subprocess.run([VINA, "--receptor", os.path.join(W, "rec_ACE_zn.pdbqt"), "--ligand", os.path.join(W, "lisinopril_rigid.pdbqt"),
                    "--center_x", "40.91", "--center_y", "34.01", "--center_z", "43.33",
                    "--size_x", "25", "--size_y", "25", "--size_z", "25",
                    "--exhaustiveness", "32", "--num_modes", "10", "--seed", "42", "--out", out],
                   capture_output=True, text=True, timeout=3600)
best = None
for l in r.stdout.splitlines():
    p = l.split()
    if len(p) == 4 and p[0] == "1":
        try: best = float(p[1])
        except ValueError: pass
print("redock best:", best)

# RMSD vs crystal (heavy atoms, same order)
pose = []
in1 = False
for l in open(out):
    if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
    if l.startswith("ENDMDL") and in1: break
    if in1 and l.startswith(("ATOM", "HETATM")):
        pose.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
P = np.array(pose); C = np.array(crys)
print("pose atoms:", len(P), "crystal atoms:", len(C))
if len(P) == len(C):
    rmsd = float(np.sqrt(((P - C) ** 2).sum(1).mean()))
    print("RMSD (all heavy atoms, same order) = %.3f A" % rmsd)
    # also centroid-shifted symmetry-free check: nearest-neighbour RMSD
    from scipy.spatial import cKDTree
    d, _ = cKDTree(C).query(P)
    print("nearest-neighbour mean distance = %.3f A" % d.mean())
