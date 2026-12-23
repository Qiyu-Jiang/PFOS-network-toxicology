# -*- coding: utf-8 -*-
"""Step 4b: pLDDT-free box tiling (all CA) for the four PDB-based receptors (ACE, NOS1, PARK7, FUS)."""
import os, json, subprocess, time
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
ANION = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo\pfos_anion.pdbqt"
SRC = {
    "ACE": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb", ""),
    "NOS1": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\4D1N.pdb", "chainA"),
    "PARK7": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1P5F.pdb", ""),
    "FUS": (r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\6G99.pdb", "model1"),
}
BOX = os.path.join(W, "pdb_tiling_boxes.json")
SCREEN = os.path.join(W, "pdb_tiling_screen.json")
FINAL = os.path.join(W, "pdb_tiling_top5_3seeds.json")

def ca_coords(pdb, mode):
    out, in1 = [], mode != "model1"
    for l in open(pdb, encoding="utf-8", errors="ignore"):
        if mode == "model1":
            if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
            if l.startswith("ENDMDL"):
                if in1: break
                continue
            if not in1: continue
        if mode == "chainA" and l[21] != "A": continue
        if l.startswith("ATOM") and l[12:16].strip() == "CA":
            out.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return np.array(out)

boxes = json.load(open(BOX)) if os.path.exists(BOX) else {}
for g, (pdb, mode) in SRC.items():
    if g in boxes: continue
    ca = ca_coords(pdb, mode)
    grid = []
    for x in np.arange(ca[:, 0].min(), ca[:, 0].max() + 1e-6, 18.0):
        for y in np.arange(ca[:, 1].min(), ca[:, 1].max() + 1e-6, 18.0):
            for z in np.arange(ca[:, 2].min(), ca[:, 2].max() + 1e-6, 18.0):
                c = np.array([x, y, z])
                if np.linalg.norm(ca - c, axis=1).min() <= 13.0:
                    grid.append([round(float(x), 2), round(float(y), 2), round(float(z), 2)])
    boxes[g] = dict(n_ca=len(ca), n_boxes=len(grid), boxes=grid)
    print(g, "CA", len(ca), "boxes", len(grid), flush=True)
json.dump(boxes, open(BOX, "w"), indent=1)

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

scr = json.load(open(SCREEN)) if os.path.exists(SCREEN) else {}
t0 = time.time()
for g, v in boxes.items():
    for i, c in enumerate(v["boxes"]):
        k = f"{g}|{i}"
        if k in scr: continue
        scr[k] = dock(g, c, 42, 8, os.path.join(W, f"pscreen_{g}_{i}.pdbqt"))
        json.dump(scr, open(SCREEN, "w"))
    print("screened", g, "%.0fs" % (time.time() - t0), flush=True)

fin = json.load(open(FINAL)) if os.path.exists(FINAL) else {}
for g, v in boxes.items():
    sc = sorted([(scr.get(f"{g}|{i}"), i) for i in range(len(v["boxes"])) if scr.get(f"{g}|{i}") is not None])
    top = [i for s, i in sc[:5]]
    for i in top:
        for seed in (42, 123, 2024):
            k = f"{g}|{i}|{seed}"
            if k in fin: continue
            fin[k] = dock(g, boxes[g]["boxes"][i], seed, 32, os.path.join(W, f"ptop_{g}_{i}_s{seed}.pdbqt"))
            json.dump(fin, open(FINAL, "w"))
    print("top5", g, top, "%.0fs" % (time.time() - t0), flush=True)

for g in boxes:
    # per-box 3-seed mean, pick best box
    best = None
    for i in range(boxes[g]["n_boxes"]):
        v = [fin.get(f"{g}|{i}|{s}") for s in (42, 123, 2024)]
        if all(x is not None for x in v):
            m = float(np.mean(v))
            if best is None or m < best[0]: best = (m, i, float(np.std(v, ddof=1)), min(v))
    print(g, "best box mean %.3f (box %s, sd %.3f, min %.3f)" % best if best else (g, None))
