# -*- coding: utf-8 -*-
import os, subprocess, numpy as np
from scipy.optimize import linear_sum_assignment

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
LIG = os.path.join(W, "lisinopril_meeko_rigid2.pdbqt")
crys = [(l[76:78].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb")
        if l.startswith("HETATM") and l[17:20].strip() == "LPR" and l[76:78].strip() != "H"]

for seed in (42, 123, 2024):
    out = os.path.join(W, f"out_lisinopril_flex_rigid2_s{seed}.pdbqt")
    r = subprocess.run([VINA, "--receptor", os.path.join(W, "ACE_rec.pdbqt"), "--ligand", LIG,
                        "--center_x", "41.01", "--center_y", "34.33", "--center_z", "46.44",
                        "--size_x", "25", "--size_y", "25", "--size_z", "25",
                        "--exhaustiveness", "32", "--num_modes", "10", "--seed", str(seed), "--out", out],
                       capture_output=True, text=True, timeout=3600)
    best = None
    for l in r.stdout.splitlines():
        p = l.split()
        if len(p) == 4 and p[0] == "1":
            try: best = float(p[1])
            except ValueError: pass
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
    print("seed", seed, "best", best, "RMSD %.3f A" % np.sqrt(np.concatenate(sq).mean()), flush=True)
