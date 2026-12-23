# -*- coding: utf-8 -*-
import json, numpy as np, pandas as pd

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"

def contacts(pose, rec, cutoff=4.0):
    lig, in1 = [], False
    for l in open(pose):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")):
            lig.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    L = np.array(lig); hit = {}
    for l in open(rec):
        if not l.startswith("ATOM"): continue
        p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if np.min(np.linalg.norm(L - p, axis=1)) <= cutoff:
            k = "%s%s%s" % (l[17:20].strip(), l[21].strip(), l[22:26].strip())
            hit[k] = hit.get(k, 0) + 1
    return sorted(hit)

c_ace = contacts(W + r"\out_ACE_zn_anion.pdbqt", W + r"\rec_ACE_zn.pdbqt")
c_fus = contacts(W + r"\out_FUS_old_zn_anion.pdbqt", W + r"\rec_FUS_old_zn.pdbqt")
print("ACE contacts", len(c_ace), c_ace)
print("FUS contacts", len(c_fus), c_fus)

res = json.load(open(W + r"\af_anion_results.json"))
rows = []
old = {"ACE": -7.954, "FUS": -7.46, "OSBP2": -7.561, "GAPDHS": -7.287, "CXXC1": -6.888,
       "NOS1": -6.775, "COX6B2": -6.572, "REC8": -5.412, "KIRREL3": -4.364, "PARK7": -1.443}
new = {"ACE": -8.805, "FUS": -7.676}
for k, v in res.items(): new[k] = v["best_anion"]
for g in old:
    rows.append(dict(gene=g, old=old[g], new_anion=new[g], delta=round(new[g] - old[g], 3)))
t = pd.DataFrame(rows).sort_values("new_anion")
t.to_csv(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\TableS8_docking_anion_redo.csv", index=False)
print(t.to_string(index=False))
json.dump({"ACE": c_ace, "FUS": c_fus}, open(W + r"\contacts_ace_fus.json", "w"), indent=1)
