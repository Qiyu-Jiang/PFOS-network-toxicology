# -*- coding: utf-8 -*-
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"

def atoms(f, want=None, model1=False):
    out, in1 = [], not model1
    for l in open(f):
        if model1:
            if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
            if l.startswith("ENDMDL") and in1: break
        if not (l.startswith("ATOM") or l.startswith("HETATM")): continue
        if want and want not in l: continue
        out.append((l[12:16].strip(), l.split()[-1], float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return out

for tag, pose, rec in [("ACE", "out_ACE_zn_anion.pdbqt", "rec_ACE_zn.pdbqt"),
                       ("FUS", "out_FUS_old_zn_anion.pdbqt", "rec_FUS_old_zn.pdbqt")]:
    zn = [a for a in atoms(W + "\\" + rec) if a[1] == "Zn"]
    lig = atoms(W + "\\" + pose, model1=True)
    z = np.array(zn[0][2:])
    d = [(np.linalg.norm(np.array(a[2:]) - z), a[0], a[1]) for a in lig]
    d.sort()
    print(tag, "Zn at", z, "| nearest ligand atoms:", [(round(x, 2), n) for x, n, _ in d[:4]])
