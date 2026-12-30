# -*- coding: utf-8 -*-
import sys
sys.path.insert(0, r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12")
import pandas as pd
from importlib import import_module
mod = import_module("132_enrichr_kegg")

D = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
t = pd.read_csv(D + r"\TableS4_PPI_topology_v3_400.csv")
t7 = pd.read_csv(D + r"\TableS4_PPI_topology_v3_700.csv")
hubs = t.loc[t.Hub_2xMedian == "Y", "GeneSymbol"].tolist()
print("hubs", len(hubs))
df = mod.enrichr_kegg(hubs, "pfos_hubs_v3")
df.to_csv(D + r"\TableS6_KEGG_hubs_v3.csv", index=False)
sig = df[df.Adjusted_P_value < 0.05]
print("sig KEGG terms", len(sig))
print(sig.head(6)[["Term", "Overlap", "Adjusted_P_value"]].to_string(index=False))
h = set(hubs); h7 = set(t7.loc[t7.Hub_2xMedian == "Y", "GeneSymbol"])
print("0.7: nodes", len(t7), "hubs", len(h7), "| of 108 hubs still in 0.7 net:", len(h & set(t7.GeneSymbol)), "still hubs:", len(h & h7))
print("top5 0.7:", t7.head(5)[["GeneSymbol", "Degree"]].values.tolist())
print("COX6B2 in 0.7?", "COX6B2" in set(t7.GeneSymbol), "| in 0.4 degree:", t.loc[t.GeneSymbol == "COX6B2", "Degree"].tolist())
