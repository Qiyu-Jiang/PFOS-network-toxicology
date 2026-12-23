# -*- coding: utf-8 -*-
import os, numpy as np
from scipy.optimize import linear_sum_assignment
W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
crys = [(l[76:78].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb")
        if l.startswith("HETATM") and l[17:20].strip() == "LPR" and l[76:78].strip() != "H"]
for seed in (42, 123, 2024):
    out = os.path.join(W, f"out_lisinopril_flex_meeko_s{seed}.pdbqt")
    if not os.path.exists(out): continue
    pose, in1 = [], False
    for l in open(out):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")):
            el = l[76:78].strip() or l.split()[-1]
            if el in ("H", "HD"): continue
            pose.append((el, float(l[30:38]), float(l[38:46]), float(l[46:54])))
    sq = []
    for el in ("C", "N", "O", "S", "F"):
        A = np.array([p[1:] for p in pose if p[0] == el]); B = np.array([c[1:] for c in crys if c[0] == el])
        if len(A) == 0 or len(A) != len(B): continue
        D = ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1); ri, ci = linear_sum_assignment(D); sq.append(D[ri, ci])
    print("seed", seed, "heavy", len(pose), "RMSD %.3f A" % np.sqrt(np.concatenate(sq).mean()))
