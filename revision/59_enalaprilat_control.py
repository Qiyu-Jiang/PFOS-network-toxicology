# -*- coding: utf-8 -*-
"""Optional control: flexible redocking of enalaprilat (EAL) into 2X90 (ACE) - fewer rotatable bonds."""
import os, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy
from scipy.optimize import linear_sum_assignment

B = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
W = os.path.join(B, "docking_redo2")
OB = r"C:\Users\Administrator\miniconda3\envs\bioinfo\Library\bin\obabel.exe"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
PDB = os.path.join(B, "2X90.pdb")

# receptor: protein + Zn
rec = []
crys = []
for l in open(PDB, encoding="utf-8", errors="ignore"):
    if l.startswith("ATOM"):
        rec.append(l.rstrip("\n"))
    elif l.startswith("HETATM") and l[17:20].strip() in ("ZN",):
        rec.append(l.rstrip("\n"))
    elif l.startswith("HETATM") and l[17:20].strip() == "EAL":
        crys.append((l[76:78].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54])))
clean = os.path.join(W, "2X90_clean.pdb"); open(clean, "w").write("\n".join(rec) + "\nEND\n")
pq = os.path.join(W, "2X90.pdbqt")
subprocess.run([OB, clean, "-O", pq, "-p", "7.4"], capture_output=True, text=True)
rq = os.path.join(W, "2X90_rec.pdbqt")
keep = [l for l in open(pq) if l.startswith(("ATOM", "HETATM")) and " HOH " not in l]
open(rq, "w").write("".join(keep) + "TER\nEND\n")
print("2X90 receptor atoms:", len(keep), "| Zn:", sum(1 for l in rec if "ZN" in l), "| EAL heavy:", len(crys))

C = np.array([c[1:] for c in crys]); cen = C.mean(0).round(2)
# enalaprilat isomeric SMILES from PubChem CID 5484597
SMI = "C[C@H](N[C@@H](CCc1ccccc1)C(O)=O)C(=O)N2CCC[C@H]2C(O)=O"
mol = Chem.AddHs(Chem.MolFromSmiles(SMI))
AllChem.EmbedMolecule(mol, randomSeed=42); AllChem.MMFFOptimizeMolecule(mol)
prep = MoleculePreparation()
pdbqt, ok, err = PDBQTWriterLegacy.write_string(prep.prepare(mol)[0])
lig = os.path.join(W, "enalaprilat_meeko.pdbqt"); open(lig, "w").write(pdbqt)
print("TORSDOF:", [l for l in pdbqt.splitlines() if "TORSDOF" in l])

for seed in (42, 123, 2024):
    out = os.path.join(W, f"out_enalaprilat_s{seed}.pdbqt")
    r = subprocess.run([VINA, "--receptor", rq, "--ligand", lig,
                        "--center_x", str(cen[0]), "--center_y", str(cen[1]), "--center_z", str(cen[2]),
                        "--size_x", "22", "--size_y", "22", "--size_z", "22",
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
    for el in ("C", "N", "O", "S"):
        A = np.array([p[1:] for p in pose if p[0] == el]); Bm = np.array([c[1:] for c in crys if c[0] == el])
        if len(A) == 0 or len(A) != len(Bm): continue
        D = ((A[:, None, :] - Bm[None, :, :]) ** 2).sum(-1); ri, ci = linear_sum_assignment(D); sq.append(D[ri, ci])
    print("seed", seed, "best", best, "RMSD %.3f A" % np.sqrt(np.concatenate(sq).mean()), flush=True)
