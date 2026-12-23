# -*- coding: utf-8 -*-
"""Final pLDDT-based results: best pose per AF target, pocket pLDDT, contact residues from the original AF file."""
import os, json
import numpy as np, pandas as pd

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
AF = {
    "REC8": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-O95072-F1-model_v6.pdb",
    "GAPDHS": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-O14556-F1-model_v6.pdb",
    "COX6B2": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q6YFQ2-F1-model_v6.pdb",
    "OSBP2": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q969R2-F1-model_v6.pdb",
    "CXXC1": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q9P0U4-F1-model_v6.pdb",
    "KIRREL3": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q8IZU9-F1-model_v6.pdb",
}
fin = json.load(open(os.path.join(W, "plddt_top3_3seeds.json")))
rows = []
for g, pdb in AF.items():
    ks = [k for k in fin if k.startswith(g + "|") and fin[k] is not None]
    kb = min(ks, key=lambda k: fin[k])
    _, box, seed = kb.split("|")
    pose = os.path.join(W, f"top_{g}_{box}_s{seed}.pdbqt")
    pts = []
    in1 = False
    for l in open(pose):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")) and l.split()[-1] not in ("H", "HD"):
            pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    P = np.array(pts)
    # AF file: CA pLDDT, and all atoms
    atoms, ca = [], []
    for l in open(pdb):
        if l.startswith("ATOM"):
            xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
            atoms.append((l[17:20].strip(), l[22:26].strip(), xyz, float(l[60:66])))
            if l[12:16].strip() == "CA": ca.append((l[22:26].strip(), float(l[60:66])))
    hit = {}
    for rn, ri, xyz, pl in atoms:
        d = np.linalg.norm(P - np.array(xyz), axis=1).min()
        if d <= 4.0: hit[(rn, ri)] = min(hit.get((rn, ri), 9), d)
    pld = dict(ca)
    pk = [pld.get(ri, np.nan) for _, ri in hit]
    rows.append(dict(gene=g, best=fin[kb], box=box, seed=seed, n_contacts=len(hit),
                     pocket_plddt_mean=round(float(np.nanmean(pk)), 1),
                     pocket_plddt_min=round(float(np.nanmin(pk)), 1),
                     residues=";".join(f"{rn}{ri}" for (rn, ri) in sorted(hit, key=lambda x: int(x[1])))))
    print(g, "best %.2f" % fin[kb], "contacts", len(hit), "pocket pLDDT mean %.0f min %.0f" % (np.nanmean(pk), np.nanmin(pk)))
pd.DataFrame(rows).to_csv(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\TableS8_af_plddt_boxes.csv", index=False)
