# -*- coding: utf-8 -*-
"""FUS with the ORIGINAL (H-containing) 6G99 model-1 receptor + Zn, anionic ligand."""
import os, subprocess, time

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo"
VINA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\bin\vina.exe"
SRC = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\FUS_6G99_model1_protein.pdb"
ZN = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\6G99.pdb"

AD = {"C": "C", "N": "N", "O": "OA", "S": "SA", "F": "F", "H": "HD"}

def conv(line):
    elem = line[76:78].strip() or line[12:16].strip()[0]
    return line.rstrip("\n")[:66].ljust(78) + AD.get(elem.upper(), "C")

lines = [conv(l) for l in open(SRC, encoding="utf-8", errors="ignore") if l.startswith("ATOM")]
# add Zn from model 1 of 6G99
in_m1 = False
for l in open(ZN, encoding="utf-8", errors="ignore"):
    if l.startswith("MODEL"):
        in_m1 = l.split()[1] == "1"; continue
    if l.startswith("ENDMDL") and in_m1: break
    if in_m1 and l.startswith("HETATM") and l[17:20].strip().upper() == "ZN":
        lines.append(l.rstrip("\n")[:66].ljust(78) + "Zn")
        break
open(os.path.join(W, "rec_FUS_H_zn.pdbqt"), "w").write("\n".join(lines) + "\nTER\nEND\n")
print("FUS H-receptor atoms:", len(lines))

for tag, rec in [("H_zn", "rec_FUS_H_zn.pdbqt"), ("H_nozn", None)]:
    if rec is None: continue
    out = os.path.join(W, f"out_FUS_{tag}_anion.pdbqt")
    t = time.time()
    r = subprocess.run([VINA, "--receptor", os.path.join(W, rec), "--ligand", os.path.join(W, "pfos_anion.pdbqt"),
                        "--center_x", "-5.96", "--center_y", "15.68", "--center_z", "-7.82",
                        "--size_x", "25", "--size_y", "25", "--size_z", "25",
                        "--exhaustiveness", "32", "--num_modes", "10", "--seed", "42", "--out", out],
                       capture_output=True, text=True, timeout=3600)
    best = None
    for line in r.stdout.splitlines():
        p = line.split()
        if len(p) == 4 and p[0] == "1":
            try: best = float(p[1])
            except ValueError: pass
    print(tag, "best", best, "%.0fs" % (time.time() - t))
