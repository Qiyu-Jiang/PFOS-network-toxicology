# -*- coding: utf-8 -*-
"""PARK7 (1P5F) and NOS1 (4D1N) re-dock with the anionic PFOS using a biologically defined box."""
import os, json, subprocess
import numpy as np

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
ANION = os.path.join(W, "pfos_anion.pdbqt")
AD = {"C": "C", "N": "N", "O": "OA", "S": "SA", "F": "F", "H": "HD", "FE": "Fe", "ZN": "Zn"}

def rec_from(pdb, out, het=(), chain=None):
    lines, het_lines = [], []
    for l in open(pdb, encoding="utf-8", errors="ignore"):
        if chain and l[21] != chain: continue
        if l.startswith("ATOM"):
            e = l[76:78].strip() or l[12:16].strip()[0]
            if e == "H": continue
            lines.append(l.rstrip("\n")[:66].ljust(78) + AD.get(e.upper(), "C"))
        elif l.startswith("HETATM") and l[17:20].strip() in het:
            e = l[76:78].strip() or l[12:16].strip()[0]
            het_lines.append(l.rstrip("\n")[:66].ljust(78) + AD.get(e.upper(), "C"))
    open(out, "w").write("\n".join(lines + het_lines) + "\nTER\nEND\n")
    return len(lines), len(het_lines)

def centroid_of(pdb, key, chain=None):
    pts = []
    for l in open(pdb, encoding="utf-8", errors="ignore"):
        if chain and l[21] != chain: continue
        if not (l.startswith("ATOM") or l.startswith("HETATM")): continue
        rn = l[17:20].strip()
        if key == "HEM" and rn != "HEM": continue
        if key == "C106" and not (rn == "CYS" and l[22:26].strip() == "106"): continue
        pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return [round(float(x), 2) for x in np.mean(pts, axis=0)], len(pts)

res = json.load(open(os.path.join(W, "af_anion_results.json")))
for gene, pdb, het, key in [("PARK7", "1P5F.pdb", (), "C106"), ("NOS1", "4D1N.pdb", ("HEM",), "HEM")]:
    P = os.path.join(W, "..", pdb); P = os.path.abspath(P)
    rec = os.path.join(W, f"rec_{gene}_zn.pdbqt")
    n1, n2 = rec_from(P, rec, het=het, chain="A" if gene == "NOS1" else None)
    c, nc = centroid_of(P, key, chain="A" if gene == "NOS1" else None)
    out = os.path.join(W, f"out_{gene}_anion.pdbqt")
    r = subprocess.run([VINA, "--receptor", rec, "--ligand", ANION,
                        "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
                        "--size_x", "22", "--size_y", "22", "--size_z", "22",
                        "--exhaustiveness", "32", "--num_modes", "10", "--seed", "42", "--out", out],
                       capture_output=True, text=True, timeout=3600)
    best = None
    for l in r.stdout.splitlines():
        p = l.split()
        if len(p) == 4 and p[0] == "1":
            try: best = float(p[1])
            except ValueError: pass
    # contacts
    lig, in1 = [], False
    for l in open(out):
        if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
        if l.startswith("ENDMDL") and in1: break
        if in1 and l.startswith(("ATOM", "HETATM")):
            lig.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    L = np.array(lig); hit = set()
    for l in open(rec):
        if not l.startswith("ATOM"): continue
        p = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        if np.min(np.linalg.norm(L - p, axis=1)) <= 4.0:
            hit.add("%s%s%s" % (l[17:20].strip(), l[21].strip(), l[22:26].strip()))
    res[gene] = dict(center=c, best_anion=best, n_contacts=len(hit), contacts=sorted(hit), rec_atoms=n1, het=n2)
    print(gene, "centre", c, "atoms", n1, n2, "best", best, "contacts", len(hit), flush=True)
json.dump(res, open(os.path.join(W, "af_anion_results.json"), "w"), indent=1)
print({k: v["best_anion"] for k, v in res.items()})
