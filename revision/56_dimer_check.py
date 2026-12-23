# -*- coding: utf-8 -*-
"""Dimer check: NOS1 (4D1N) and PARK7 (1P5F) biological assemblies -> re-run best & 2nd-best boxes."""
import os, subprocess, json
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
OB = r"C:\Users\Administrator\miniconda3\envs\bioinfo\Library\bin\obabel.exe"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
ANION = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo\pfos_anion.pdbqt"
BOX = json.load(open(os.path.join(W, "pdb_tiling_boxes.json")))

for g, pdbid, het in [("NOS1", "4D1N", ("HEM",)), ("PARK7", "1P5F", ())]:
    url = f"https://files.rcsb.org/download/{pdbid}.pdb1"
    f = os.path.join(W, f"{pdbid}.pdb1")
    if not os.path.exists(f):
        r = subprocess.run(["curl", "-s", "-m", "180", "-o", f, url])
    # clean: ATOM + het
    lines = []
    for l in open(f, encoding="utf-8", errors="ignore"):
        if l.startswith("ATOM"): lines.append(l.rstrip("\n"))
        elif l.startswith("HETATM") and l[17:20].strip() in het: lines.append(l.rstrip("\n"))
    clean = os.path.join(W, f"{g}_dimer_clean.pdb")
    open(clean, "w").write("\n".join(lines) + "\nEND\n")
    pq = os.path.join(W, f"{g}_dimer.pdbqt")
    subprocess.run([OB, clean, "-O", pq, "-p", "7.4"], capture_output=True, text=True)
    rec = os.path.join(W, f"{g}_dimer_rec.pdbqt")
    keep = [l for l in open(pq) if l.startswith(("ATOM", "HETATM")) and " HOH " not in l]
    open(rec, "w").write("".join(keep) + "TER\nEND\n")
    print(g, "dimer atoms:", len(keep), "| chains:", sorted(set(l[21] for l in lines if l.startswith("ATOM"))))

    boxes = BOX[g]["boxes"]
    for i in (int(BOX[g]["boxes"] and 0),):
        pass
    # best + second-best box indices from the monomer top5 runs
    top = {"NOS1": [11, 22], "PARK7": [0, 2]}[g]
    for i in top:
        c = boxes[i]
        for seed in (42, 123, 2024):
            out = os.path.join(W, f"dimer_{g}_{i}_s{seed}.pdbqt")
            r = subprocess.run([VINA, "--receptor", rec, "--ligand", ANION,
                                "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
                                "--size_x", "26", "--size_y", "26", "--size_z", "26",
                                "--exhaustiveness", "32", "--num_modes", "3", "--seed", str(seed), "--out", out],
                               capture_output=True, text=True, timeout=3600)
            best = None
            for l in r.stdout.splitlines():
                p = l.split()
                if len(p) == 4 and p[0] == "1":
                    try: best = float(p[1])
                    except ValueError: pass
            print(" ", g, "box", i, "seed", seed, best, flush=True)
