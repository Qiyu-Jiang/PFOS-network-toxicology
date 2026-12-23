# -*- coding: utf-8 -*-
"""Step 4a: pLDDT-based box tiling for the six AlphaFold receptors (pLDDT >= 70 only, 26 A boxes, 18 A spacing)."""
import os, json
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
AF = {
    "REC8": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-O95072-F1-model_v6.pdb",
    "GAPDHS": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-O14556-F1-model_v6.pdb",
    "COX6B2": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q6YFQ2-F1-model_v6.pdb",
    "OSBP2": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q969R2-F1-model_v6.pdb",
    "CXXC1": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q9P0U4-F1-model_v6.pdb",
    "KIRREL3": r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking\AF-Q8IZU9-F1-model_v6.pdb",
}

out = {}
for g, pdb in AF.items():
    ca = []
    for l in open(pdb):
        if l.startswith("ATOM") and l[12:16].strip() == "CA":
            ca.append((float(l[30:38]), float(l[38:46]), float(l[46:54]), float(l[60:66])))
    ca = np.array(ca)
    hi = ca[ca[:, 3] >= 70]
    lo_frac = 1 - len(hi) / len(ca)
    lo = ca[:, :3].min(0); hh = ca[:, :3].max(0)
    # grid of centres spaced 18 A over the bounding box of high-pLDDT residues
    grid = []
    for x in np.arange(hi[:, 0].min(), hi[:, 0].max() + 1e-6, 18.0):
        for y in np.arange(hi[:, 1].min(), hi[:, 1].max() + 1e-6, 18.0):
            for z in np.arange(hi[:, 2].min(), hi[:, 2].max() + 1e-6, 18.0):
                c = np.array([x, y, z])
                d = np.linalg.norm(hi[:, :3] - c, axis=1).min()
                if d <= 13.0:   # centre within half-box of a high-pLDDT CA
                    grid.append([round(float(x), 2), round(float(y), 2), round(float(z), 2)])
    out[g] = dict(n_ca=len(ca), mean_plddt=round(float(ca[:, 3].mean()), 1), frac_below70=round(float(lo_frac), 3),
                  n_boxes=len(grid), boxes=grid)
    print("%-8s CA %4d | mean pLDDT %.1f | <70 %.0f%% | boxes %d" % (g, len(ca), ca[:, 3].mean(), 100 * lo_frac, len(grid)))
json.dump(out, open(os.path.join(W, "plddt_boxes.json"), "w"), indent=1)
print("total boxes:", sum(v["n_boxes"] for v in out.values()))
