# -*- coding: utf-8 -*-
"""Re-dock the six AlphaFold-model receptors with the anionic PFOS, box centred on the previous best pose;
collect contact residues for the new best pose."""
import os, json, subprocess, time
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"
REPO = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
ANION = os.path.join(W, "pfos_anion.pdbqt")
OUT = os.path.join(W, "af_anion_results.json")
res = json.load(open(OUT)) if os.path.exists(OUT) else {}

def pose_centroid(path):
    pts, in1 = [], False
    for l in open(path):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")):
            pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return [round(float(x), 2) for x in np.mean(pts, axis=0)], len(pts)

def contacts(pose, rec, cutoff=4.0):
    """residues (name+number) within cutoff of any ligand atom of MODEL 1"""
    lig, in1 = [], False
    for l in open(pose):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")):
            lig.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    L = np.array(lig)
    hit = {}
    for l in open(rec):
        if not l.startswith("ATOM"): continue
        p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if np.min(np.linalg.norm(L - p, axis=1)) <= cutoff:
            key = "%s%s%s" % (l[17:20].strip(), l[21].strip(), l[22:26].strip())
            hit[key] = hit.get(key, 0) + 1
    return hit

for t in ["REC8", "GAPDHS", "COX6B2", "OSBP2", "CXXC1", "KIRREL3"]:
    if t in res: continue
    old = os.path.join(REPO, "data", "docking", f"out_{t}.pdbqt")
    c, n = pose_centroid(old)
    out = os.path.join(W, f"out_{t}_anion.pdbqt")
    t0 = time.time()
    r = subprocess.run([VINA, "--receptor", os.path.join(REPO, "data", "docking", f"rec_{t}.pdbqt"),
                        "--ligand", ANION, "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
                        "--size_x", "22", "--size_y", "22", "--size_z", "22",
                        "--exhaustiveness", "32", "--num_modes", "10", "--seed", "42", "--out", out],
                       capture_output=True, text=True, timeout=3600)
    best = None
    for l in r.stdout.splitlines():
        p = l.split()
        if len(p) == 4 and p[0] == "1":
            try: best = float(p[1])
            except ValueError: pass
    cts = contacts(out, os.path.join(REPO, "data", "docking", f"rec_{t}.pdbqt"))
    res[t] = dict(center=c, best_anion=best, n_contacts=len(cts), contacts=sorted(cts), sec=round(time.time() - t0))
    json.dump(res, open(OUT, "w"), indent=1)
    print(t, "centre", c, "best", best, "contacts", len(cts), "%.0fs" % (time.time() - t0), flush=True)
print(json.dumps({k: v["best_anion"] for k, v in res.items()}, indent=1))
