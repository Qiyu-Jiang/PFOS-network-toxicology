# -*- coding: utf-8 -*-
"""Step 4b: screen all pLDDT-based boxes (1 seed, exhaustiveness 4); then re-run the top-3 boxes per protein with 3 seeds (exh 32)."""
import os, json, subprocess, time
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
ANION = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo\pfos_anion.pdbqt"
SCREEN = os.path.join(W, "plddt_screen.json")
FINAL = os.path.join(W, "plddt_top3_3seeds.json")
boxes = json.load(open(os.path.join(W, "plddt_boxes.json")))
scr = json.load(open(SCREEN)) if os.path.exists(SCREEN) else {}

def dock(g, c, seed, exh, out):
    r = subprocess.run([VINA, "--receptor", os.path.join(W, f"{g}_rec.pdbqt"), "--ligand", ANION,
                        "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
                        "--size_x", "26", "--size_y", "26", "--size_z", "26",
                        "--exhaustiveness", str(exh), "--num_modes", "3", "--seed", str(seed), "--out", out],
                       capture_output=True, text=True, timeout=3600)
    for l in r.stdout.splitlines():
        p = l.split()
        if len(p) == 4 and p[0] == "1":
            try: return float(p[1])
            except ValueError: pass
    return None

t0 = time.time()
for g, v in boxes.items():
    for i, c in enumerate(v["boxes"]):
        key = f"{g}|{i}"
        if key in scr: continue
        scr[key] = dock(g, c, 42, 4, os.path.join(W, f"screen_{g}_{i}.pdbqt"))
        json.dump(scr, open(SCREEN, "w"))
    print("screened", g, "%.0fs" % (time.time() - t0), flush=True)

# top-3 boxes per protein -> 3 seeds, exh 32
fin = json.load(open(FINAL)) if os.path.exists(FINAL) else {}
for g, v in boxes.items():
    sc = sorted([(scr.get(f"{g}|{i}"), i) for i in range(len(v["boxes"])) if scr.get(f"{g}|{i}") is not None])
    top = [i for s, i in sc[:3]]
    for i in top:
        c = v["boxes"][i]
        for seed in (42, 123, 2024):
            key = f"{g}|{i}|{seed}"
            if key in fin: continue
            fin[key] = dock(g, c, seed, 32, os.path.join(W, f"top_{g}_{i}_s{seed}.pdbqt"))
            json.dump(fin, open(FINAL, "w"))
    print("top3", g, top, "%.0fs" % (time.time() - t0), flush=True)

for g in boxes:
    vals = [fin.get(f"{g}|{i}|{s}") for i in range(len(boxes[g]["boxes"])) for s in (42, 123, 2024)]
    vals = [x for x in vals if x is not None]
    if vals: print("%-8s best %.3f | mean of top %.3f | n %d" % (g, min(vals), np.mean(vals), len(vals)))
