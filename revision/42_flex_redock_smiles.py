# -*- coding: utf-8 -*-
"""Flexible redocking with a valence-correct torsion tree: lisinopril built from its SMILES via obabel."""
import os, subprocess, numpy as np
from scipy.optimize import linear_sum_assignment

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
OB = r"C:\Users\Administrator\miniconda3\envs\bioinfo\Library\bin\obabel.exe"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
SMI = "O=C(O)C2N(C(=O)C(NC(C(=O)O)CCc1ccccc1)CCCCN)CCC2"

out_pq = os.path.join(W, "lisinopril_smiles.pdbqt")
_env = dict(os.environ)
_env["BABEL_DATADIR"] = r"C:\Users\Administrator\miniconda3\envs\bioinfo\share\openbabel"
r = subprocess.run([OB, "-:" + SMI, "-O", out_pq, "-p", "7.4", "--gen3d"], capture_output=True, text=True, env=_env)
txt = open(out_pq).read()
n_br = txt.count("BRANCH")
print("obabel:", r.stderr.strip()[:120], "| BRANCH count:", n_br)

out = os.path.join(W, "out_lisinopril_flex_smiles.pdbqt")
r = subprocess.run([VINA, "--receptor", os.path.join(W, "ACE_rec.pdbqt"), "--ligand", out_pq,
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
print("flexible (SMILES) redock best:", best)

# RMSD: element-wise optimal assignment (symmetry-aware upper bound)
EL = {"C": "C", "N": "N", "O": "O", "S": "S", "F": "F"}
crys = [(l[76:78].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb")
        if l.startswith("HETATM") and l[17:20].strip() == "LPR" and l[76:78].strip() != "H"]
pose, in1 = [], False
for l in open(out):
    if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
    if l.startswith("ENDMDL") and in1: break
    if in1 and l.startswith(("ATOM", "HETATM")):
        el = l[76:78].strip() or l.split()[-1]
        if el in ("H", "HD"): continue
        pose.append((el, float(l[30:38]), float(l[38:46]), float(l[46:54])))
print("pose heavy", len(pose), "crystal heavy", len(crys))
sq = []
for el in ("C", "N", "O", "S", "F"):
    A = np.array([p[1:] for p in pose if p[0] == el])
    B = np.array([c[1:] for c in crys if c[0] == el])
    if len(A) == 0 or len(A) != len(B): continue
    D = ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)
    ri, ci = linear_sum_assignment(D)
    sq.append(D[ri, ci])
    print(el, len(A), "rmsd %.3f" % np.sqrt(D[ri, ci].mean()))
allsq = np.concatenate(sq)
print("symmetry-aware RMSD = %.3f A" % np.sqrt(allsq.mean()))
