# -*- coding: utf-8 -*-
"""Redocking validation on 1O86 (ACE + lisinopril): rigid lisinopril -> same receptor (Zn kept)."""
import os, subprocess, numpy as np
from scipy.spatial import cKDTree

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
PDB = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb"
AD = {"C": "C", "N": "N", "O": "OA", "S": "SA", "F": "F"}

rec, lig, crys = [], [], []
for l in open(PDB, encoding="utf-8", errors="ignore"):
    if l.startswith("ATOM"):
        e = l[76:78].strip() or l[12:16].strip()[0]
        if e == "H": continue
        rec.append(l.rstrip("\n")[:66].ljust(78) + AD.get(e.upper(), "C"))
    elif l.startswith("HETATM") and l[17:20].strip() == "ZN":
        rec.append(l.rstrip("\n")[:66].ljust(78) + "Zn")
    elif l.startswith("HETATM") and l[17:20].strip() == "LPR":
        e = l[76:78].strip() or l[12:16].strip()[0]
        lig.append(l.rstrip("\n")[:66].ljust(78) + AD.get(e.upper(), "C"))
        crys.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
open(os.path.join(W, "rec_1O86_zn.pdbqt"), "w").write("\n".join(rec) + "\nTER\nEND\n")
open(os.path.join(W, "lisinopril_1O86_rigid.pdbqt"), "w").write("ROOT\n" + "\n".join(lig) + "\nENDROOT\nTORSDOF 0\n")
C = np.array(crys); cen = C.mean(0).round(2)
print("receptor atoms", len(rec), "| LPR atoms", len(lig), "| centroid", cen)

out = os.path.join(W, "out_lisinopril_1O86_redock.pdbqt")
r = subprocess.run([VINA, "--receptor", os.path.join(W, "rec_1O86_zn.pdbqt"), "--ligand", os.path.join(W, "lisinopril_1O86_rigid.pdbqt"),
                    "--center_x", str(cen[0]), "--center_y", str(cen[1]), "--center_z", str(cen[2]),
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

pose, in1 = [], False
for l in open(out):
    if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
    if l.startswith("ENDMDL") and in1: break
    if in1 and l.startswith(("ATOM", "HETATM")):
        pose.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
P = np.array(pose)
if len(P) == len(C):
    print("atoms", len(P), "| RMSD (order-matched) = %.3f A" % np.sqrt(((P - C) ** 2).sum(1).mean()))
d, _ = cKDTree(C).query(P)
print("nearest-neighbour mean = %.3f A" % d.mean())
