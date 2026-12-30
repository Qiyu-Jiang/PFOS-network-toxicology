# -*- coding: utf-8 -*-
"""Fetch Ensembl Compara medaka orthologues for the 389 intersection genes (incremental, retrying)."""
import json, time, urllib.request, urllib.parse, os
import pandas as pd

OUT = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\orthologs_389_ensembl.csv"
S1 = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\results\TableS1_intersection_genes.csv"
HDR = {"Content-Type": "application/json", "Expect": ""}


def get(url, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=HDR)
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read())
        except Exception as e:
            if k == tries - 1:
                raise
            time.sleep(2 + 3 * k)


s1 = pd.read_csv(S1)
genes = s1["GeneSymbol"].astype(str).tolist()
done = set()
rows = []
if os.path.exists(OUT):
    old = pd.read_csv(OUT)
    done = set(old.symbol[old.type.astype(str).str.len() > 0])
    rows = old.to_dict("records")
    print("resume; done", len(done), flush=True)

for i, sym in enumerate(genes):
    if sym in done:
        continue
    try:
        s = get("https://rest.ensembl.org/lookup/symbol/homo_sapiens/%s?content-type=application/json" % urllib.parse.quote(sym))
        ensg = s.get("id") or ""
        if not ensg:
            rows.append(dict(symbol=sym, human_ensg="", medaka="", type="none", perc_id=""))
        else:
            d = get("https://rest.ensembl.org/homology/id/homo_sapiens/%s?target_species=oryzias_latipes;content-type=application/json" % ensg)
            hs = d["data"][0]["homologies"]
            med = [h for h in hs if h.get("target", {}).get("taxon_id") == 8090]
            if not med:
                rows.append(dict(symbol=sym, human_ensg=ensg, medaka="", type="none", perc_id=""))
            for h in med:
                rows.append(dict(symbol=sym, human_ensg=ensg, medaka=h["target"]["id"],
                                 type=h["type"], perc_id=h["target"].get("perc_id", "")))
    except Exception as e:
        rows.append(dict(symbol=sym, human_ensg="", medaka="", type="err", perc_id=str(e)[:80]))
    if i % 25 == 0:
        pd.DataFrame(rows).to_csv(OUT, index=False)
        print(i, sym, len(rows), flush=True)
    time.sleep(0.05)

df = pd.DataFrame(rows)
df.to_csv(OUT, index=False)
print("rows", len(df), "| genes with orthologs:", df.loc[df.medaka != "", "symbol"].nunique(),
      "| err:", (df.type == "err").sum())
print(df.type.value_counts().to_dict())
