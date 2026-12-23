# -*- coding: utf-8 -*-
"""Step B: dock the anionic PFOS into the 10 hydrogenated receptors, 3 seeds each."""
import os, json, subprocess, time
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
ANION = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo\pfos_anion.pdbqt"
OUT = os.path.join(W, "docking_h_3seeds.json")
res = json.load(open(OUT)) if os.path.exists(OUT) else {}

# boxes: ACE (lisinopril 1O86), FUS (RNA), NOS1 (HEM), PARK7 (Cys106), AF (old pose centroid, 22 A)
BOX = {
    "ACE": ([41.01, 34.33, 46.44], 25),
    "FUS": ([-5.96, 15.68, -7.82], 22),
    "NOS1": (None, 22),
    "PARK7": ([30.89, 27.94, 32.84], 22),
    "REC8": ([-12.63, -7.98, -1.78], 22),
    "GAPDHS": ([-6.5, 7.62, 2.76], 22),
    "COX6B2": ([0.54, -7.74, 9.54], 22),
    "OSBP2": ([8.85, 0.69, -2.36], 22),
    "CXXC1": ([-12.54, 3.22, -7.7], 22),
    "KIRREL3": ([8.99, -0.27, -4.77], 22),
}

# NOS1 HEM centroid (chain A) from 4D1N
pts = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\4D1N.pdb")
       if l.startswith("HETATM") and l[17:20].strip() == "HEM" and l[21] == "A"]
BOX["NOS1"] = ([round(float(x), 2) for x in np.mean(pts, axis=0)], 22)
print("NOS1 box", BOX["NOS1"])

# KIRREL3 old pose centroid recompute
def pose_c(path):
    p = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in open(path) if l.startswith("ATOM")]
    return [round(float(x), 2) for x in np.mean(p, axis=0)]
for g in ["REC8", "GAPDHS", "COX6B2", "OSBP2", "CXXC1", "KIRREL3"]:
    c = pose_c(os.path.join(r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\docking", f"out_{g}.pdbqt"))
    BOX[g] = (c, 22)
print("boxes", BOX)

for g, (c, sz) in BOX.items():
    for seed in (42, 123, 2024):
        key = f"{g}|{seed}"
        if key in res: continue
        out = os.path.join(W, f"out_{g}_s{seed}.pdbqt")
        t0 = time.time()
        r = subprocess.run([VINA, "--receptor", os.path.join(W, f"{g}_rec.pdbqt"), "--ligand", ANION,
                            "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
                            "--size_x", str(sz), "--size_y", str(sz), "--size_z", str(sz),
                            "--exhaustiveness", "32", "--num_modes", "10", "--seed", str(seed), "--out", out],
                           capture_output=True, text=True, timeout=3600)
        best = None
        for l in r.stdout.splitlines():
            p = l.split()
            if len(p) == 4 and p[0] == "1":
                try: best = float(p[1])
                except ValueError: pass
        res[key] = best
        json.dump(res, open(OUT, "w"), indent=1)
        print(key, best, "%.0fs" % (time.time() - t0), flush=True)

for g in BOX:
    v = [res.get(f"{g}|{s}") for s in (42, 123, 2024) if res.get(f"{g}|{s}") is not None]
    if v: print("%-8s mean %.3f  sd %.3f  min %.3f" % (g, np.mean(v), np.std(v, ddof=1) if len(v) > 1 else 0, min(v)))
