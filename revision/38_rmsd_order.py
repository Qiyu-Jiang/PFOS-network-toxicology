# -*- coding: utf-8 -*-
import numpy as np
from scipy.spatial import cKDTree

PDB = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb"
POSE = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2\out_lisinopril_redock_h.pdbqt"

crys = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(PDB)
        if l.startswith("HETATM") and l[17:20].strip() == "LPR" and l[76:78].strip() != "H"]
pose, in1 = [], False
for l in open(POSE):
    if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
    if l.startswith("ENDMDL") and in1: break
    if in1 and l.startswith(("ATOM", "HETATM")) and l.split()[-1] not in ("H", "HD"):
        pose.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
C, P = np.array(crys), np.array(pose)
print("crystal heavy", len(C), "| pose heavy", len(P))
if len(C) == len(P):
    print("order-matched RMSD = %.3f A" % np.sqrt(((C - P) ** 2).sum(1).mean()))
d, _ = cKDTree(C).query(P)
print("nearest-neighbour mean = %.3f A | max %.2f" % (d.mean(), d.max()))
