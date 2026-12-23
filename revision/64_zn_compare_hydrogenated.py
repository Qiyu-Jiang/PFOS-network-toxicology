# -*- coding: utf-8 -*-
"""Zn vs no-Zn comparison on the CURRENT hydrogenated receptors (site boxes, 3 seeds), plus Zn distances
for site-focused and blind-box poses."""
import os, subprocess
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
OB = r"C:\Users\Administrator\miniconda3\envs\bioinfo\Library\bin\obabel.exe"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
ANION = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo\pfos_anion.pdbqt"

# --- build no-Zn hydrogenated receptors from the clean PDBs ---
for g in ("ACE", "FUS"):
    clean = os.path.join(W, f"{g}_clean.pdb")
    lines = [l for l in open(clean) if not (l.startswith("HETATM") and l[17:20].strip() == "ZN")]
    nz = os.path.join(W, f"{g}_nozn_clean.pdb"); open(nz, "w").write("".join(lines))
    pq = os.path.join(W, f"{g}_nozn.pdbqt")
    subprocess.run([OB, nz, "-O", pq, "-p", "7.4"], capture_output=True, text=True)
    rec = os.path.join(W, f"{g}_nozn_rec.pdbqt")
    keep = [l for l in open(pq) if l.startswith(("ATOM", "HETATM")) and " HOH " not in l]
    open(rec, "w").write("".join(keep) + "TER\nEND\n")
    print(g, "no-Zn receptor atoms:", len(keep))

BOX = {"ACE": (41.01, 34.33, 46.44, 25), "FUS": (-5.96, 15.68, -7.82, 22)}
res = {}
for g, (x, y, z, sz) in BOX.items():
    for zn in ("zn", "nozn"):
        rec = os.path.join(W, f"{g}_rec.pdbqt" if zn == "zn" else f"{g}_nozn_rec.pdbqt")
        for seed in (42, 123, 2024):
            out = os.path.join(W, f"zncmp_{g}_{zn}_s{seed}.pdbqt")
            r = subprocess.run([VINA, "--receptor", rec, "--ligand", ANION,
                                "--center_x", str(x), "--center_y", str(y), "--center_z", str(z),
                                "--size_x", str(sz), "--size_y", str(sz), "--size_z", str(sz),
                                "--exhaustiveness", "32", "--num_modes", "10", "--seed", str(seed), "--out", out],
                               capture_output=True, text=True, timeout=3600)
            best = None
            for l in r.stdout.splitlines():
                p = l.split()
                if len(p) == 4 and p[0] == "1":
                    try: best = float(p[1])
                    except ValueError: pass
            res[f"{g}|{zn}|{seed}"] = best
    for zn in ("zn", "nozn"):
        v = [res[f"{g}|{zn}|{s}"] for s in (42, 123, 2024)]
        print(g, zn, ["%.3f" % x if x else None for x in v], "mean %.3f" % np.mean([x for x in v if x]))

# --- Zn distances: site-focused vs blind poses ---
def lig_atoms(f):
    pts, in1 = [], False
    for l in open(f):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")) and l.split()[-1] not in ("H", "HD"):
            pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return np.array(pts)

for g, znfile in [("ACE", os.path.join(W, "ACE_rec.pdbqt")), ("FUS", os.path.join(W, "FUS_rec.pdbqt"))]:
    zn = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(znfile)
                   if l.startswith("HETATM") and l.split()[-1].strip() == "Zn"])
    if len(zn) == 0: print(g, "no Zn found"); continue
    for tag, f in [("site", os.path.join(W, f"out_{g}_s42.pdbqt") if g == "ACE" else os.path.join(W, "out_FUS_s42.pdbqt")),
                   ("blind", os.path.join(W, "ptop_ACE_16_s2024.pdbqt") if g == "ACE" else os.path.join(W, "ptop_FUS_5_s42.pdbqt"))]:
        P = lig_atoms(f)
        print(g, tag, "min dist to Zn = %.2f A" % np.sqrt(((P[:, None, :] - zn[None, :, :]) ** 2).sum(-1)).min())
