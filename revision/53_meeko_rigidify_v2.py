# -*- coding: utf-8 -*-
"""Meeko rigidify attempt 2: correct SMARTS ([CX3](=O)[OX1-0] for deprotonated carboxyl) + per-smarts index lists."""
import os
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
SMI = "C1C[C@H](N(C1)C(=O)[C@H](CCCCN)N[C@@H](CCC2=CC=CC=C2)C(=O)[O-])C(=O)[O-]"
mol = Chem.AddHs(Chem.MolFromSmiles(SMI))
AllChem.EmbedMolecule(mol, randomSeed=42)
AllChem.MMFFOptimizeMolecule(mol)

smarts = ["[CX3](=O)[NX3]", "[CX3](=O)[O]"]
idx = []
for sm in smarts:
    patt = Chem.MolFromSmarts(sm)
    ms = mol.GetSubstructMatches(patt)
    print(sm, "matches:", len(ms))
    idx.append([(int(m[0]), int(m[1])) for m in ms])
print("indices:", idx)

for variant in ["per-smarts-list"]:
    try:
        prep = MoleculePreparation(rigidify_bonds_smarts=smarts, rigidify_bonds_indices=[(0, 1), (0, 1)])
        setups = prep.prepare(mol)
        pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
        print("OK TORSDOF:", [l for l in pdbqt.splitlines() if "TORSDOF" in l], "| BRANCH:", pdbqt.count("BRANCH"))
        open(os.path.join(W, "lisinopril_meeko_rigid2.pdbqt"), "w").write(pdbqt)
    except Exception as e:
        print("fail:", repr(e)[:200])
