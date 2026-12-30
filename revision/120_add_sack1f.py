# -*- coding: utf-8 -*-
"""Add SACK1F (FAM83F) orthologues and recompute the testable set / nominal count."""
import json, urllib.request
import pandas as pd, numpy as np

D = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
orth = pd.read_csv(D + r"\orthologs_389_fast.csv")

# fetch perc_id for the three medaka orthologues (optional but nice)
def get(u):
    return json.loads(urllib.request.urlopen(urllib.request.Request(u, headers={"Content-Type": "application/json"}), timeout=60).read())

try:
    d = get("https://rest.ensembl.org/homology/id/homo_sapiens/ENSG00000133477?target_species=oryzias_latipes;content-type=application/json")
    hs = [h for h in d["data"][0]["homologies"] if h.get("target", {}).get("taxon_id") == 8090]
    info = {h["target"]["id"]: (h["type"], h["target"].get("perc_id", "")) for h in hs}
except Exception as e:
    print("homology fetch err", e); info = {}

rows = []
for mid, (typ, pid) in info.items():
    rows.append(dict(symbol="SACK1F", human_ensg="ENSG00000133477", medaka=mid, type=typ, perc_id=pid))
print("adding", rows)

orth = orth[orth.symbol != "SACK1F"]
orth = pd.concat([orth, pd.DataFrame(rows)], ignore_index=True)
orth.to_csv(D + r"\orthologs_389_fast.csv", index=False)

lim = pd.read_csv(D + r"\medaka_limma_exposedVs0.csv").set_index("ENSEMBL")
o = orth[orth.medaka.isin(lim.index)].copy()
o["P"] = o.medaka.map(lim["P.Value"]); o["adjP"] = o.medaka.map(lim["adj.P.Val"]); o["lfc"] = o.medaka.map(lim["logFC"])
with_orth = set(o.symbol.unique())
sig = int(o.groupby("symbol")["P"].apply(lambda s: (s < 0.05).any()).sum())
print("testable:", len(with_orth), "| nominal sig:", sig, "| %.1f%%" % (100 * sig / len(with_orth)))

lst = o.groupby("symbol").agg(n_orth=("medaka", "size"), orthologues=("medaka", lambda x: ";".join(x)),
                              lfc=("lfc", lambda x: ";".join("%.2f" % v for v in x)),
                              adjP=("adjP", lambda x: ";".join("%.2f" % v for v in x)),
                              minP=("P", "min")).reset_index()
lst["nominal_sig"] = lst.minP < 0.05
lst.to_csv(D + r"\S3c_testable_orthologues.csv", index=False)
print(lst[lst.symbol == "SACK1F"].to_string(index=False))
print("S3c rows", len(lst), "sig", int(lst.nominal_sig.sum()))
