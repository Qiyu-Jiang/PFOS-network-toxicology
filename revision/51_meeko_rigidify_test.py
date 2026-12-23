# -*- coding: utf-8 -*-
import os, subprocess, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
SMI = "C1C[C@H](N(C1)C(=O)[C@H](CCCCN)N[C@@H](CCC2=CC=CC=C2)C(=O)O)C(=O)O"
mol = Chem.AddHs(Chem.MolFromSmiles(SMI))
AllChem.EmbedMolecule(mol, randomSeed=42)
AllChem.MMFFOptimizeMolecule(mol)

smarts = ["[CX3](=O)[NX3]", "[CX3](=O)[OX2H1]"]
idx = []
for sm in smarts:
    patt = Chem.MolFromSmarts(sm)
    for m in mol.GetSubstructMatches(patt):
        idx.append((int(m[0]), int(m[1])))
print("rigidified bonds:", idx)
prep = MoleculePreparation(rigidify_bonds_smarts=smarts, rigidify_bonds_indices=idx)
setups = prep.prepare(mol)
pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
print("TORSDOF:", [l for l in pdbqt.splitlines() if "TORSDOF" in l], "| BRANCH:", pdbqt.count("BRANCH"))
open(os.path.join(W, "lisinopril_meeko_rigid.pdbqt"), "w").write(pdbqt)
