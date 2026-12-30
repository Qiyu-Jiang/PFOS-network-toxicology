# -*- coding: utf-8 -*-
"""Independent check of the CTD claims (report 1.1)."""
import pandas as pd

CTD = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\CTD_chem_gene_ixns.csv.gz"
S1 = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\results\TableS1_intersection_genes.csv"

cols = ["ChemicalName", "ChemicalID", "CasRN", "GeneSymbol", "GeneID", "GeneForms", "Organism",
        "OrganismID", "Interaction", "InteractionActions", "PubMedIDs"]
d = pd.read_csv(CTD, skiprows=27, names=cols, low_memory=False)
print("rows", len(d))
print("columns sample:", d.ChemicalID.head(2).tolist())

pf = d[d.CasRN == "1763-23-1"]
print("PFOS rows", len(pf), "| unique chem ids", pf.ChemicalID.unique()[:5])
print(pf.Organism.value_counts().head(10).to_string())
print("unique symbols all:", pf.GeneSymbol.nunique())
hum = pf[pf.Organism == "Homo sapiens"]
print("human rows", len(hum), "unique human symbols", hum.GeneSymbol.nunique())

cnt_all = pf.groupby("GeneSymbol").size()
cnt_hum = hum.groupby("GeneSymbol").size()
print("all>=1", (cnt_all >= 1).sum(), ">=5", (cnt_all >= 5).sum(), ">=10", (cnt_all >= 10).sum())
print("hum>=5", (cnt_hum >= 5).sum(), ">=10", (cnt_hum >= 10).sum())

s1 = pd.read_csv(S1)
genes = s1.GeneSymbol.astype(str).str.upper().tolist()
print("389 list", len(genes))
up = pf.assign(S=pf.GeneSymbol.astype(str).str.upper())
uh = hum.assign(S=hum.GeneSymbol.astype(str).str.upper())
ca = up.groupby("S").size(); ch = uh.groupby("S").size()
in_all = [g for g in genes if g in ca.index]
in_hum = [g for g in genes if g in ch.index]
print("389 with any-species records:", len(in_all), "| with human records:", len(in_hum))
print("median records (389, all species):", ca.reindex(genes).dropna().median(),
      "| human-only median:", ch.reindex(genes).dropna().median())
print("389 single-record (all):", (ca.reindex(genes).dropna() == 1).sum(),
      ">=5:", (ca.reindex(genes).dropna() >= 5).sum())
print("389 single-record (human):", (ch.reindex(genes).dropna() == 1).sum(),
      ">=5:", (ch.reindex(genes).dropna() >= 5).sum())

for g in ["REC8", "DNAH1", "GAPDHS", "COX6B2"]:
    sub = pf[pf.GeneSymbol.str.upper() == g]
    print("\n===", g, len(sub), "rows")
    print(sub[["Organism", "Interaction", "InteractionActions"]].to_string(index=False))
