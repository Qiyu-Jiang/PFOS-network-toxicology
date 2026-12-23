# -*- coding: utf-8 -*-
"""In-place symmetry-corrected heavy-atom RMSD with template bond orders (works for poses without MODEL records).
Also runs the two missing rigid lisinopril seeds and cleans up temp files."""
import os, subprocess
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

B = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
W = os.path.join(B, "docking_redo2")
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
T2E = {"A": "C", "OA": "O", "NA": "N", "HD": "H", "SA": "S", "C": "C", "N": "N", "O": "O", "S": "S",
       "F": "F", "P": "P", "Cl": "Cl", "Zn": "Zn", "Fe": "Fe"}
SMI = {"LPR": "NCCCC[C@H](N[C@@H](CCc1ccccc1)C(O)=O)C(=O)N2CCC[C@H]2C(O)=O",
       "EAL": "C[C@H](N[C@@H](CCc1ccccc1)C(O)=O)C(=O)N2CCC[C@H]2C(O)=O"}
TMP = []


def _pdb_from_pdbqt(pdbqt, out, model=1):
    lines, cur, has_model = [], 1, False
    for l in open(pdbqt):
        if l.startswith("MODEL"): has_model = True; cur = int(l.split()[1]); continue
        if l.startswith("ENDMDL"): continue
        if l.startswith(("ATOM", "HETATM")) and (cur == model if has_model else True):
            t = (l[76:78].strip() or l.split()[-1])
            if t in ("H", "HD"): continue
            lines.append(l[:66].rstrip("\n").ljust(66) + "          " + T2E.get(t, "C"))
    open(out, "w").write("\n".join(lines) + "\nEND\n"); TMP.append(out)


def _pdb_from_crys(pdb, resname, out):
    lines = [l[:66].rstrip("\n").ljust(66) + "          " + (l[76:78].strip() or l.split()[-1])
             for l in open(pdb) if l.startswith("HETATM") and l[17:20].strip() == resname]
    open(out, "w").write("\n".join(lines) + "\nEND\n"); TMP.append(out)


def mol_with_template(pdb_file, key):
    m = Chem.MolFromPDBFile(pdb_file, removeHs=True, sanitize=False)
    tmpl = Chem.MolFromSmiles(SMI[key])
    m = AllChem.AssignBondOrdersFromTemplate(tmpl, m)
    Chem.SanitizeMol(m)
    return m


def inplace_rmsd(pose, crys):
    P = pose.GetConformer().GetPositions(); C = crys.GetConformer().GetPositions()
    ms = pose.GetSubstructMatches(crys, uniquify=False, maxMatches=200000)
    best = min(float(np.sqrt(((P[list(m)] - C) ** 2).sum(1).mean())) for m in ms) if ms else None
    return best, len(ms)


# ---- run the two missing rigid lisinopril seeds ----
lig = os.path.join(W, "lisinopril_rigid_h.pdbqt")
for seed in (123, 2024):
    out = os.path.join(W, f"out_lisinopril_rigid_h_s{seed}.pdbqt")
    if not os.path.exists(out):
        r = subprocess.run([VINA, "--receptor", os.path.join(W, "ACE_rec.pdbqt"), "--ligand", lig,
                            "--center_x", "41.01", "--center_y", "34.33", "--center_z", "46.44",
                            "--size_x", "25", "--size_y", "25", "--size_z", "25",
                            "--exhaustiveness", "32", "--num_modes", "10", "--seed", str(seed), "--out", out],
                           capture_output=True, text=True, timeout=3600)
        print("docked rigid seed", seed, "exists:", os.path.exists(out), flush=True)

# ---- RMSD table ----
tests = [("lisinopril_flex", "out_lisinopril_flex_rigid2_s%d.pdbqt", "LPR", (42, 123, 2024)),
         ("enalaprilat_flex", "out_enalaprilat_s%d.pdbqt", "EAL", (42, 123, 2024)),
         ("enalaprilat_rigid", "out_enalaprilat_rigid_s%d.pdbqt", "EAL", (42, 123, 2024)),
         ("lisinopril_rigid", "out_lisinopril_rigid_h_s%d.pdbqt", "LPR", (42, 123, 2024))]
for tag, pat, key, seeds in tests:
    for s in seeds:
        f = os.path.join(W, pat % s)
        if not os.path.exists(f):
            print(tag, s, "missing"); continue
        p = os.path.join(W, "_tmp_pose.pdb"); _pdb_from_pdbqt(f, p)
        c = os.path.join(W, "_tmp_crys.pdb"); _pdb_from_crys(os.path.join(B, "1O86.pdb" if key == "LPR" else "2X90.pdb"), key, c)
        try:
            pm = mol_with_template(p, key); cm = mol_with_template(c, key)
            r, n = inplace_rmsd(pm, cm)
            print("%-18s %-5s in-place sym-corrected RMSD = %s A (n=%d)" % (tag, s, ("%.3f" % r) if r else None, n), flush=True)
        except Exception as e:
            print(tag, s, "ERR", repr(e)[:150])

for t in TMP:
    try: os.remove(t)
    except OSError: pass
print("temp files removed:", len(TMP))
