# -*- coding: utf-8 -*-
"""Rigid-body redock with the H-added lisinopril (all atoms in ROOT)."""
import os, subprocess, numpy as np
from scipy.spatial import cKDTree

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"

at = [l for l in open(os.path.join(W, "lisinopril.pdbqt")) if l.startswith(("ATOM", "HETATM"))]
rig = "ROOT\n" + "".join(at) + "ENDROOT\nTORSDOF 0\n"
open(os.path.join(W, "lisinopril_rigid_h.pdbqt"), "w").write(rig)
print("rigid ligand atoms:", len(at))

out = os.path.join(W, "out_lisinopril_rigid_h.pdbqt")
r = subprocess.run([VINA, "--receptor", os.path.join(W, "ACE_rec.pdbqt"), "--ligand", os.path.join(W, "lisinopril_rigid_h.pdbqt"),
                    "--center_x", "41.01", "--center_y", "34.33", "--center_z", "46.44",
                    "--size_x", "25", "--size_y", "25", "--size_z", "25",
                    "--exhaustiveness", "32", "--num_modes", "10", "--seed", "42", "--out", out],
                   capture_output=True, text=True, timeout=3600)
best = None
for l in r.stdout.splitlines():
    p = l.split()
    if len(p) == 4 and p[0] == "1":
        try: best = float(p[1])
        except ValueError: pass
print("rigid redock best:", best)

crys = np.array([(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb")
                 if l.startswith("HETATM") and l[17:20].strip() == "LPR" and l[76:78].strip() != "H"])
pose, in1 = [], False
for l in open(out):
    if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
    if l.startswith("ENDMDL") and in1: break
    if in1 and l.startswith(("ATOM", "HETATM")) and l.split()[-1] not in ("H", "HD"):
        pose.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
P = np.array(pose)
print("pose heavy", len(P), "crystal heavy", len(crys))
if len(P) == len(crys):
    print("order-matched RMSD = %.3f A" % np.sqrt(((P - crys) ** 2).sum(1).mean()))
d, _ = cKDTree(crys).query(P)
print("NN mean %.3f" % d.mean())
