# -*- coding: utf-8 -*-
"""Step A: build clean PDBs (protein + Zn/HEM) for the 10 docked receptors; then obabel -p 7.4 -> PDBQT."""
import os, subprocess, glob

W = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\docking_redo2"
os.makedirs(W, exist_ok=True)
OB = r"C:\Users\Administrator\miniconda3\envs\bioinfo\Library\bin\obabel.exe"
REPO = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload"
SRC = {
    "ACE":   (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1O86.pdb", "", ("ZN",), None),
    "FUS":   (r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\6G99.pdb", "model1", ("ZN",), None),
    "NOS1":  (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\4D1N.pdb", "", ("HEM",), "A"),
    "PARK7": (r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\1P5F.pdb", "", (), None),
    "REC8":   (REPO + r"\data\docking\AF-O95072-F1-model_v6.pdb", "", (), None),
    "GAPDHS": (REPO + r"\data\docking\AF-O14556-F1-model_v6.pdb", "", (), None),
    "COX6B2": (REPO + r"\data\docking\AF-Q6YFQ2-F1-model_v6.pdb", "", (), None),
    "OSBP2":  (REPO + r"\data\docking\AF-Q969R2-F1-model_v6.pdb", "", (), None),
    "CXXC1":  (REPO + r"\data\docking\AF-Q9P0U4-F1-model_v6.pdb", "", (), None),
    "KIRREL3": (REPO + r"\data\docking\AF-Q8IZU9-F1-model_v6.pdb", "", (), None),
}

for g, (pdb, mode, het, chain) in SRC.items():
    out = os.path.join(W, f"{g}_clean.pdb")
    lines = []
    in1 = mode != "model1"
    for l in open(pdb, encoding="utf-8", errors="ignore"):
        if mode == "model1":
            if l.startswith("MODEL"): in1 = l.split()[1] == "1"; continue
            if l.startswith("ENDMDL"):
                if in1: break
                continue
            if not in1: continue
        if chain and l[21] != chain: continue
        if l.startswith("ATOM"):
            lines.append(l.rstrip("\n"))
        elif l.startswith("HETATM") and l[17:20].strip() in het:
            lines.append(l.rstrip("\n"))
    open(out, "w").write("\n".join(lines) + "\nEND\n")
    # obabel: add hydrogens at pH 7.4, write PDBQT
    pq = os.path.join(W, f"{g}.pdbqt")
    r = subprocess.run([OB, out, "-O", pq, "-p", "7.4"], capture_output=True, text=True)
    nH = sum(1 for l in open(pq) if l.startswith("ATOM") and l.split()[-1] in ("H", "HD"))
    n = sum(1 for l in open(pq) if l.startswith(("ATOM", "HETATM")))
    print("%-8s atoms %5d | H %4d | %s" % (g, n, nH, r.stderr.strip()[:80]), flush=True)
