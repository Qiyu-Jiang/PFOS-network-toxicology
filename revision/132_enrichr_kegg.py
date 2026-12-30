# -*- coding: utf-8 -*-
"""Enrichr KEGG (via HTTP multipart) for a gene list; returns all terms sorted by adjusted p."""
import json
import pandas as pd
import requests


def enrichr_kegg(genes, description="pfos_hubs"):
    r = requests.post("https://maayanlab.cloud/Enrichr/addList",
                      files={"list": (None, "\n".join(genes)), "description": (None, description)}, timeout=120)
    uid = r.json()["userListId"]
    url = "https://maayanlab.cloud/Enrichr/enrich?userListId=%d&backgroundType=KEGG_2021_Human" % uid
    js = requests.get(url, timeout=120).json()
    rows = []
    for v in js["KEGG_2021_Human"]:
        rows.append(dict(Term=v[1], Overlap=len(v[5]), P_value=v[2], Adjusted_P_value=v[6], Odds_Ratio=v[3], Combined_Score=v[4],
                         Genes=";".join(v[5])))
    df = pd.DataFrame(rows).sort_values("Adjusted_P_value").reset_index(drop=True)
    return df


if __name__ == "__main__":
    old = pd.read_csv(r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\results\TableS4_PPI_topology.csv")
    hubs = old.loc[old.Hub_2xMedian == "Y", "GeneSymbol"].tolist()
    print("old hubs", len(hubs))
    df = enrichr_kegg(hubs)
    sig = df[df.Adjusted_P_value < 0.05]
    print("sig terms", len(sig), "| top:", sig.Term.head(3).tolist(), sig.Adjusted_P_value.head(3).round(3).tolist())
