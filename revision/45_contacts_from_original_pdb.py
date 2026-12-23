# -*- coding: utf-8 -*-
"""Step 3: contact-residue table from the ORIGINAL PDB / AlphaFold files (by coordinates, not obabel residue names)."""
import os, json
import numpy as np, pandas as pd

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
ORIG = {
    "ACE": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb", ""),
    "FUS": (r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\6G99.pdb", "model1"),
    "NOS1": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\4D1N.pdb", "chainA"),
    "PARK7": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1P5F.pdb", ""),
    "REC8": (r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-O95072-F1-model_v6.pdb", ""),
    "GAPDHS": (r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-O14556-F1-model_v6.pdb", ""),
    "COX6B2": (r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q6YFQ2-F1-model_v6.pdb", ""),
    "OSBP2": (r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q969R2-F1-model_v6.pdb", ""),
    "CXXC1": (r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q9P0U4-F1-model_v6.pdb", ""),
    "KIRREL3": (r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q8IZU9-F1-model_v6.pdb", ""),
}
POSE = {"ACE": "out_ACE_s42.pdbqt", "FUS": "out_FUS_s42.pdbqt", "NOS1": "out_NOS1_s42.pdbqt",
        "PARK7": "out_PARK7_v2_s42.pdbqt", "REC8": "out_REC8_s42.pdbqt", "GAPDHS": "out_GAPDHS_s42.pdbqt",
        "COX6B2": "out_COX6B2_s42.pdbqt", "OSBP2": "out_OSBP2_s42.pdbqt", "CXXC1": "out_CXXC1_s42.pdbqt",
        "KIRREL3": "out_KIRREL3_s42.pdbqt"}

def orig_atoms(pdb, mode):
    out, in1 = [], mode != "model1"
    for l in open(pdb, encoding="utf-8", errors="ignore"):
        if mode == "model1":
            if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
            if l.startswith("ENDMDL"):
                if in1: break
                continue
            if not in1: continue
        if mode == "chainA" and l[21] != "A": continue
        if l.startswith("ATOM") and l[12:16].strip() != "H":
            out.append((l[17:20].strip(), l[22:26].strip(), l[12:16].strip(),
                        float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return out

def pose_lig(path):
    pts, in1 = [], False
    for l in open(path):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")) and l.split()[-1] not in ("H", "HD"):
            pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return np.array(pts)

rows = []
for g, (pdb, mode) in ORIG.items():
    A = orig_atoms(pdb, mode)
    P = pose_lig(os.path.join(W, POSE[g]))
    res = {}
    for rn, ri, an, x, y, z in A:
        d = np.linalg.norm(P - np.array([x, y, z]), axis=1).min()
        if d <= 4.0:
            k = (rn, ri)
            res.setdefault(k, []).append((an, round(float(d), 2)))
    for (rn, ri), v in res.items():
        rows.append(dict(gene=g, resname=rn, resseq=ri, n_atoms=len(v),
                         min_dist=min(x[1] for x in v), atoms=";".join(a for a, _ in v)))
    print(g, "contact residues:", len(res), flush=True)

df = pd.DataFrame(rows).sort_values(["gene", "min_dist"])
df.to_csv(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\TableS14_contact_residues.csv", index=False)
print(df.groupby("gene").size().to_dict())
print(df[df.gene == "ACE"].head(20).to_string(index=False))
