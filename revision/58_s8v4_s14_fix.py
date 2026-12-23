# -*- coding: utf-8 -*-
import pandas as pd, numpy as np

base = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"

# --- S8 v4 ---
df = pd.read_csv(base + r"\TableS8_docking_final_v3.csv")
df["Note"] = df["Note"].fillna("")
for i, r in df.iterrows():
    g = r["Gene"]
    if g == "PARK7":
        df.at[i, "Note"] = "dimer (pdb1) box0 −8.765 ± 0.014; box2 −8.567 ± 0.312 (unstable); not at Cys106"
    elif g == "ACE":
        df.at[i, "Note"] = "overlaps the lisinopril binding cleft (min 1.0 Å from crystal ligand); contacts do not involve the catalytic Zn-coordinating residues (4.3 Å from Zn)"
    elif g == "NOS1":
        df.at[i, "Note"] = "contacts: 15 residues + HEM (non-covalent, 2.9 Å; 7.7 Å from Fe); dimer A–D box11 −9.245±0.007, box22 −9.248±0.005"
    elif g == "FUS":
        df.at[i, "Note"] = "contacts: 4 protein residues + U1 (RNA); lowest score; no defined pocket"
df.to_csv(base + r"\TableS8_docking_final_v4.csv", index=False)
print(df[["Gene", "Blind_mean", "SD", "Contacts_blind", "Note"]].to_string(index=False))

# --- S14: add HEM for NOS1 ---
s14 = pd.read_csv(base + r"\TableS14_contact_residues_blind.csv")
hem = pd.DataFrame([dict(gene="NOS1", box="11", seed="2024", resname="HEM", resseq="750", min_dist=2.9)])
s14 = pd.concat([s14, hem], ignore_index=True)
s14.to_csv(base + r"\TableS14_contact_residues_blind.csv", index=False)
print("\nS14 NOS1 rows:", len(s14[s14.gene == "NOS1"]), "(15 residues + HEM)")
print(s14[s14.gene == "FUS"].to_string(index=False))
