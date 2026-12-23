# -*- coding: utf-8 -*-
"""Run Vina: ACE / FUS with/without Zn, anionic vs neutral PFOS."""
import subprocess, os, time, itertools, json

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
REPO = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload"
NEUT = os.path.join(REPO, "data", "docking", "pfos_ligand.pdbqt")
ANION = os.path.join(W, "pfos_anion.pdbqt")
CENT = {"ACE": [-4.89, 10.07, 15.28], "FUS": [-5.96, 15.68, -7.82]}   # placeholder, overwritten below
# recompute centroids from files
import numpy as np
def centroid(pdb, resname=None, resset=None, model1=False):
    pts, in_m1 = [], not model1
    for line in open(pdb, encoding="utf-8", errors="ignore"):
        if model1:
            if line.startswith("MODEL"): in_m1 = line.split()[1] == "1"; continue
            if line.startswith("ENDMDL") and in_m1: break
        if not (line.startswith("ATOM") or line.startswith("HETATM")): continue
        r = line[17:20].strip().upper()
        if resname and r != resname: continue
        if resset and r not in resset: continue
        pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return [round(float(x), 2) for x in np.mean(pts, axis=0)]

CENT["ACE"] = centroid(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O8A.pdb", resname="NXA")
CENT["FUS"] = centroid(r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\6G99.pdb", resset={"U", "G"}, model1=True)
print("centres:", CENT)

def run(rec, lig, center, out, seed=42, exh=32, size=25):
    cmd = [VINA, "--receptor", rec, "--ligand", lig,
           "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
           "--size_x", str(size), "--size_y", str(size), "--size_z", str(size),
           "--exhaustiveness", str(exh), "--num_modes", "10", "--seed", str(seed), "--out", out]
    t = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=7200)
    best = None
    for line in r.stdout.splitlines():
        p = line.split()
        if len(p) == 4 and p[0] == "1":
            try: best = float(p[1])
            except ValueError: pass
    print("%s | best %.3f | %.0fs | rc=%d" % (os.path.basename(out), best if best is not None else float("nan"), time.time() - t, r.returncode), flush=True)
    return best

res = {}
for gene in ["ACE", "FUS"]:
    for zn in ["zn", "nozn"]:
        for lig, lname in [(ANION, "anion"), (NEUT, "neutral")]:
            out = os.path.join(W, f"out_{gene}_{zn}_{lname}.pdbqt")
            res[f"{gene}|{zn}|{lname}"] = run(os.path.join(W, f"rec_{gene}_{zn}.pdbqt"), lig, CENT[gene], out)
json.dump(res, open(os.path.join(W, "zn_charge_results.json"), "w"), indent=1)
print(json.dumps(res, indent=1))
