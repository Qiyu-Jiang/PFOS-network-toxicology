# -*- coding: utf-8 -*-
import numpy as np
W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"

def model1_atoms(f):
    out, in1 = [], False
    for l in open(f):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")):
            out.append((l.split()[-1], float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return out

# NOS1: distance to HEM (as part of receptor)
hem = np.array([(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(W + r"\NOS1_clean.pdb") if l.startswith("HETATM")])
lig = np.array([a[1:] for a in model1_atoms(W + r"\out_NOS1_s42.pdbqt")])
d = np.sqrt(((lig[:, None, :] - hem[None, :, :]) ** 2).sum(-1)).min()
print("NOS1: nearest ligand-atom to HEM = %.2f A" % d)

zn = np.array([[float(x) for x in l.split()[6:9]] for l in open(W + r"\ACE_clean.pdb") if l.startswith("HETATM") and "ZN" in l])
lig = np.array([a[1:] for a in model1_atoms(W + r"\out_ACE_s42.pdbqt")])
print("ACE: nearest ligand-atom to Zn = %.2f A" % np.sqrt(((lig[:, None, :] - zn[None, :, :]) ** 2).sum(-1)).min())

zn = np.array([[float(x) for x in l.split()[6:9]] for l in open(W + r"\FUS_clean.pdb") if l.startswith("HETATM") and "ZN" in l])
lig = np.array([a[1:] for a in model1_atoms(W + r"\out_FUS_s42.pdbqt")])
print("FUS: nearest ligand-atom to Zn = %.2f A" % np.sqrt(((lig[:, None, :] - zn[None, :, :]) ** 2).sum(-1)).min())
