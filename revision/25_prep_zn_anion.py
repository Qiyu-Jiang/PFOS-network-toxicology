# -*- coding: utf-8 -*-
"""R2-6: rebuild ACE / FUS receptors WITH Zn and prepare the anionic PFOS ligand."""
import os, re, math

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"
os.makedirs(W, exist_ok=True)
REPO = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload"
AD = {"C": "C", "N": "N", "O": "OA", "S": "SA", "F": "F", "H": "HD", "P": "P", "CL": "Cl", "ZN": "Zn"}
AD_POLAR = {"N": "N", "O": "OA", "S": "SA"}


def conv(line, elem):
    """ATOM/HETATM line -> PDBQT line (keep coords, append AD type)."""
    return line.rstrip("\n")[:66].ljust(78) + AD.get(elem.upper(), "C")


def make_rec(pdb, out, keep_zn, model1=False, want_chains=None):
    atoms = []
    in_m1 = not model1
    zn = []
    for line in open(pdb, encoding="utf-8", errors="ignore"):
        if model1:
            if line.startswith("MODEL"):
                in_m1 = line.split()[1] == "1"; continue
            if line.startswith("ENDMDL"):
                if in_m1: break
                continue
            if not in_m1: continue
        if line.startswith("ATOM"):
            elem = line[76:78].strip() or line[12:16].strip()[0]
            if elem.upper() == "H": continue
            atoms.append(conv(line, elem))
        elif line.startswith("HETATM"):
            res = line[17:20].strip().upper()
            if res == "ZN":
                zn.append(conv(line, "ZN"))
    lines = atoms + (zn if keep_zn else []) + ["TER", "END"]
    open(out, "w").write("\n".join(lines) + "\n")
    return len(atoms), len(zn)


def centroid(pdb, resname=None, model1=False, resset=None):
    pts = []
    in_m1 = not model1
    for line in open(pdb, encoding="utf-8", errors="ignore"):
        if model1:
            if line.startswith("MODEL"): in_m1 = line.split()[1] == "1"; continue
            if line.startswith("ENDMDL") and in_m1: break
        if not (line.startswith("ATOM") or line.startswith("HETATM")): continue
        r = line[17:20].strip().upper()
        if resname and r != resname: continue
        if resset and r not in resset: continue
        pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    n = len(pts)
    return [round(sum(p[i] for p in pts) / n, 2) for i in range(3)], n


ACE = os.path.join(W, "..", "1O8A.pdb")
ACE = os.path.abspath(ACE)
FUS = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\6G99.pdb"

n, z = make_rec(ACE, os.path.join(W, "rec_ACE_zn.pdbqt"), True)
print("ACE with Zn:", n, "atoms +", z, "Zn")
n, z = make_rec(ACE, os.path.join(W, "rec_ACE_nozn.pdbqt"), False)
print("ACE no Zn:", n)
n, z = make_rec(FUS, os.path.join(W, "rec_FUS_zn.pdbqt"), True, model1=True)
print("FUS with Zn:", n, "atoms +", z, "Zn")
n, z = make_rec(FUS, os.path.join(W, "rec_FUS_nozn.pdbqt"), False, model1=True)
print("FUS no Zn:", n)

c_ace, n_ace = centroid(ACE, resname="NXA")
c_fus, n_fus = centroid(FUS, resset={"U", "G"}, model1=True)
print("ACE lisinopril centroid:", c_ace, n_ace, "| FUS RNA centroid:", c_fus, n_fus)

# --- anionic PFOS pdbqt (remove the sulfonic H) ---
lig = open(os.path.join(REPO, "data", "docking", "pfos_ligand.pdbqt")).read().split("\n")
out, i = [], 0
while i < len(lig):
    l = lig[i]
    if l.startswith("ATOM") and l.split()[2] == "H":
        i += 1; continue
    if l.startswith("BRANCH  10  13"):
        # keep the O13 atom, drop its H and the (now empty) branch wrapper
        i += 1
        while i < len(lig) and not lig[i].startswith("ENDBRANCH"):
            if not (lig[i].startswith("ATOM") and lig[i].split()[2] == "H"):
                out.append(lig[i])
            i += 1
        i += 1; continue
    out.append(l); i += 1
txt = "\n".join(out).replace("REMARK SMILES O=S(=O)(O)", "REMARK SMILES O=S(=O)([O-])").replace("TORSDOF 9", "TORSDOF 8")
open(os.path.join(W, "pfos_anion.pdbqt"), "w").write(txt + "\n")
print("anion ligand atoms:", sum(1 for x in out if x.startswith("ATOM")))
print("\n".join(x for x in out if x.startswith(("REMARK SMILES", "BRANCH", "ENDBRANCH", "TORSDOF", "ATOM     1", "ATOM    13", "ATOM    14"))))
