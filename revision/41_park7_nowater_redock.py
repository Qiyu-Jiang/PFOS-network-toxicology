# -*- coding: utf-8 -*-
import subprocess, os, json
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
ANION = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo\pfos_anion.pdbqt"

# --- 1. PARK7: drop the 20 HOH atoms obabel kept, rewrite rigid receptor ---
keep = [l for l in open(os.path.join(W, "PARK7_v2.pdbqt")) if l.startswith(("ATOM", "HETATM")) and " HOH " not in l]
open(os.path.join(W, "PARK7_v2_rec.pdbqt"), "w").write("".join(keep) + "TER\nEND\n")
print("PARK7 atoms after HOH removal:", len(keep))

res = json.load(open(os.path.join(W, "docking_h_3seeds.json")))
for seed in (42, 123, 2024):
    out = os.path.join(W, f"out_PARK7_v2_s{seed}.pdbqt")
    r = subprocess.run([VINA, "--receptor", os.path.join(W, "PARK7_v2_rec.pdbqt"), "--ligand", ANION,
                        "--center_x", "30.89", "--center_y", "27.94", "--center_z", "32.84",
                        "--size_x", "22", "--size_y", "22", "--size_z", "22",
                        "--exhaustiveness", "32", "--num_modes", "10", "--seed", str(seed), "--out", out],
                       capture_output=True, text=True, timeout=3600)
    best = None
    for l in r.stdout.splitlines():
        p = l.split()
        if len(p) == 4 and p[0] == "1":
            try: best = float(p[1])
            except ValueError: pass
    print("PARK7_v2", seed, best, flush=True)
    res[f"PARK7_v2|{seed}"] = best
json.dump(res, open(os.path.join(W, "docking_h_3seeds.json"), "w"), indent=1)
v = [res[f"PARK7_v2|{s}"] for s in (42, 123, 2024)]
print("PARK7_v2 mean %.3f sd %.3f" % (np.mean(v), np.std(v, ddof=1)))
