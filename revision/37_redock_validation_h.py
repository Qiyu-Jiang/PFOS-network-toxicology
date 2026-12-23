# -*- coding: utf-8 -*-
"""Redocking validation v2: hydrogenated 1O86 receptor + flexible lisinopril (H added at pH 7.4)."""
import os, subprocess, numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
OB = r"C:\Users\Administrator\miniconda3\envs\bioinfo\Library\bin\obabel.exe"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
PDB = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb"

lpr, crys = [], {}
for l in open(PDB, encoding="utf-8", errors="ignore"):
    if l.startswith("HETATM") and l[17:20].strip() == "LPR":
        lpr.append(l.rstrip("\n"))
        if l[76:78].strip() != "H":
            crys[l[12:16].strip()] = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
open(os.path.join(W, "lisinopril.pdb"), "w").write("\n".join(lpr) + "\nEND\n")
subprocess.run([OB, os.path.join(W, "lisinopril.pdb"), "-O", os.path.join(W, "lisinopril.pdbqt"), "-p", "7.4"], capture_output=True, text=True)
print("lisinopril pdbqt atoms:", sum(1 for l in open(os.path.join(W, "lisinopril.pdbqt")) if l.startswith("ATOM")))

out = os.path.join(W, "out_lisinopril_redock_h.pdbqt")
r = subprocess.run([VINA, "--receptor", os.path.join(W, "ACE_rec.pdbqt"), "--ligand", os.path.join(W, "lisinopril.pdbqt"),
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
print("redock (H-added receptor, flexible ligand) best:", best)

pose = {}
in1 = False
for l in open(out):
    if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
    if l.startswith("ENDMDL") and in1: break
    if in1 and l.startswith(("ATOM", "HETATM")):
        n = l[12:16].strip()
        if l.split()[-1] not in ("H", "HD") and n in crys:
            pose[n] = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
common = sorted(set(pose) & set(crys))
d = np.array([np.linalg.norm(np.array(pose[k]) - np.array(crys[k])) for k in common])
print("matched heavy atoms:", len(common), "| RMSD %.3f A | max %.2f" % (float(np.sqrt((d ** 2).mean())), float(d.max())))
