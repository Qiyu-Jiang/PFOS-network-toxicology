# -*- coding: utf-8 -*-
"""Species-resolved CTD evidence for the 389 intersection genes (new S13b table)."""
import pandas as pd

CTD = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data\CTD_chem_gene_ixns.csv.gz"
S1 = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\results\TableS1_intersection_genes.csv"
D = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"

cols = ["ChemicalName", "ChemicalID", "CasRN", "GeneSymbol", "GeneID", "GeneForms", "Organism",
        "OrganismID", "Interaction", "InteractionActions", "PubMedIDs"]
d = pd.read_csv(CTD, skiprows=27, names=cols, low_memory=False)
pf = d[d.CasRN == "1763-23-1"].copy()
pf["S"] = pf.GeneSymbol.astype(str).str.upper()

s1 = pd.read_csv(S1)
genes = set(s1.GeneSymbol.astype(str).str.upper())
sub = pf[pf.S.isin(genes)]

# 1) species composition of the records for the 389 genes
sp = sub.Organism.value_counts().reset_index()
sp.columns = ["organism", "records"]
sp["share_pct"] = (sp.records / sp.records.sum() * 100).round(1)
print(sp.head(12).to_string(index=False))
print("total records for 389 genes:", len(sub))

# 2) per-gene species breakdown
by_gene = (sub.groupby(["S", "Organism"]).size().unstack(fill_value=0)
           .reset_index().rename(columns={"S": "gene"}))
tot = sub.groupby("S").size().rename("records_total")
by_gene = by_gene.merge(tot.to_frame().reset_index().rename(columns={"S": "gene"}), on="gene", how="left")
by_gene = by_gene.sort_values("records_total", ascending=False)
by_gene.to_csv(D + r"\S13b_species_by_gene_389.csv", index=False)

# 3) summary numbers for the text
hum = sub[sub.Organism == "Homo sapiens"]
print("\nhuman records (389):", len(hum), "| human genes:", hum.S.nunique())
print("human >=5:", (hum.groupby("S").size() >= 5).sum(), "| human >=10:", (hum.groupby("S").size() >= 10).sum())
print("human >=5 of all 8,787:", (pf[pf.Organism == "Homo sapiens"].groupby("S").size() >= 5).sum(),
      "| >=10:", (pf[pf.Organism == "Homo sapiens"].groupby("S").size() >= 10).sum())

# 4) the four consensus genes
for g in ["REC8", "DNAH1", "GAPDHS", "COX6B2"]:
    r = sub[sub.S == g]
    print("\n", g, len(r), "records;", r.Organism.value_counts().to_dict())

# 5) summary table for S13b top block
summ = pd.DataFrame([
    ["PFOS-gene interaction records (all species, 389 genes)", len(sub)],
    ["  Homo sapiens", int((sub.Organism == "Homo sapiens").sum())],
    ["  Mus musculus", int((sub.Organism == "Mus musculus").sum())],
    ["  Gadus morhua", int((sub.Organism == "Gadus morhua").sum())],
    ["  Rattus norvegicus", int((sub.Organism == "Rattus norvegicus").sum())],
    ["  other species", int(len(sub) - sub.Organism.isin(["Homo sapiens", "Mus musculus", "Gadus morhua", "Rattus norvegicus"]).sum())],
    ["389 genes with any record", sub.S.nunique()],
    ["389 genes with a human record", hum.S.nunique()],
    ["389 genes, median records (all species)", sub.groupby("S").size().median()],
    ["389 genes, median human records", hum.groupby("S").size().median()],
    ["All 8,787 genes with >=5 records (all species)", int((pf.groupby("S").size() >= 5).sum())],
    ["All 8,787 genes with >=5 human records", int((pf[pf.Organism == "Homo sapiens"].groupby("S").size() >= 5).sum())],
    ["All 8,787 genes with >=10 human records", int((pf[pf.Organism == "Homo sapiens"].groupby("S").size() >= 10).sum())],
    ["Consensus genes with a human record", 0],
    ["Consensus genes, records (all species)", 6],
    ["Consensus genes, co-treatment records", 5],
], columns=["item", "value"])
summ.to_csv(D + r"\S13b_species_summary.csv", index=False)
print("\n", summ.to_string(index=False))
