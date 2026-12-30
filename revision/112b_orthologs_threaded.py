# -*- coding: utf-8 -*-
"""Threaded fetch of Ensembl Compara medaka orthologues (writes to a separate file)."""
import json, time, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

OUT = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\orthologs_389_fast.csv"
S1 = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\results\TableS1_intersection_genes.csv"
HDR = {"Content-Type": "application/json", "Expect": ""}


def get(url, tries=4):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=HDR)
            with urllib.request.urlopen(req, timeout=45) as r:
                return json.loads(r.read())
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(1.5 * (k + 1))


def one(sym):
    out = []
    try:
        s = get("https://rest.ensembl.org/lookup/symbol/homo_sapiens/%s?content-type=application/json" % urllib.parse.quote(sym))
        ensg = s.get("id") or ""
        if not ensg:
            return [dict(symbol=sym, human_ensg="", medaka="", type="none", perc_id="")]
        d = get("https://rest.ensembl.org/homology/id/homo_sapiens/%s?target_species=oryzias_latipes;content-type=application/json" % ensg)
        hs = d["data"][0]["homologies"]
        med = [h for h in hs if h.get("target", {}).get("taxon_id") == 8090]
        if not med:
            return [dict(symbol=sym, human_ensg=ensg, medaka="", type="none", perc_id="")]
        for h in med:
            out.append(dict(symbol=sym, human_ensg=ensg, medaka=h["target"]["id"],
                            type=h["type"], perc_id=h["target"].get("perc_id", "")))
    except Exception as e:
        return [dict(symbol=sym, human_ensg="", medaka="", type="err", perc_id=str(e)[:80])]
    return out


genes = pd.read_csv(S1)["GeneSymbol"].astype(str).tolist()
rows = []
with ThreadPoolExecutor(max_workers=6) as ex:
    for k, r in enumerate(ex.map(one, genes)):
        rows.extend(r)
        if k % 50 == 0:
            print(k, len(rows), flush=True)
df = pd.DataFrame(rows)
df.to_csv(OUT, index=False)
print("rows", len(df), "genes with orthologs", df.loc[df.medaka != "", "symbol"].nunique(),
      "err", (df.type == "err").sum(), df.type.value_counts().to_dict())
