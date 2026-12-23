# -*- coding: utf-8 -*-
"""Recompute contact residues for the 4 PDB targets from the BLIND-box best pose."""
import os, json
import numpy as np, pandas as pd

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
ORIG = {
    "ACE": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb", ""),
    "NOS1": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\4D1N.pdb", "chainA"),
    "PARK7": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1P5F.pdb", ""),
    "FUS": (r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\6G99.pdb", "model1"),
}
fin = json.load(open(os.path.join(W, "pdb_tiling_top5_3seeds.json")))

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
            out.append((l[17:20].strip(), l[22:26].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54])))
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
    ks = [k for k in fin if k.startswith(g + "|") and fin[k] is not None]
    kb = min(ks, key=lambda k: fin[k])
    _, box, seed = kb.split("|")
    pose = os.path.join(W, f"ptop_{g}_{box}_s{seed}.pdbqt")
    P = pose_lig(pose)
    A = orig_atoms(pdb, mode)
    hit = {}
    for rn, ri, x, y, z in A:
        d = float(np.linalg.norm(P - np.array([x, y, z]), axis=1).min())
        if d <= 4.0: hit[(rn, ri)] = min(hit.get((rn, ri), 9), d)
    for (rn, ri), d in sorted(hit.items(), key=lambda kv: kv[1]):
        rows.append(dict(gene=g, box=box, seed=seed, resname=rn, resseq=ri, min_dist=round(d, 2)))
    print(g, "box", box, "seed", seed, "score", fin[kb], "contacts", len(hit), flush=True)
    print("   ", "; ".join(f"{rn}{ri}({d:.1f})" for (rn, ri), d in sorted(hit.items(), key=lambda kv: kv[1])))

df = pd.DataFrame(rows)
df.to_csv(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\TableS14_contact_residues_blind.csv", index=False)
print(df.groupby("gene").size().to_dict())
