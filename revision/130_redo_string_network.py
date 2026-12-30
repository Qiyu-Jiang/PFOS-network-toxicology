# -*- coding: utf-8 -*-
"""Re-run the STRING PPI network using Ensembl gene IDs (fixes the VDR -> CYP27B1 mis-resolution)."""
import io, json, time, urllib.parse, urllib.request
import pandas as pd, networkx as nx
import community as community_louvain

D = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
S1 = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\results\TableS1_intersection_genes.csv"

s1 = pd.read_csv(S1)
sym = s1["GeneSymbol"].astype(str).tolist()
orth = pd.read_csv(D + r"\orthologs_389_fast.csv").drop_duplicates("symbol")
ens = orth.set_index("symbol")["human_ensg"].to_dict()
missing = [g for g in sym if not str(ens.get(g, "")).startswith("ENSG")]
print("symbols", len(sym), "missing ENSG", missing[:10], len(missing))
ids = [ens[g] for g in sym if str(ens.get(g, "")).startswith("ENSG")]

# ---- map Ensembl -> STRING id ----
def post(url, params):
    data = urllib.parse.urlencode(params).encode()
    return urllib.request.urlopen(url, data=data, timeout=120).read()

res = json.loads(post("https://string-db.org/api/json/get_string_ids",
                      {"identifiers": "\r".join(ids), "species": 9606, "limit": 1}))
print("string ids returned", len(res))
q2 = {r["queryItem"]: r for r in res}
rows = []
for g, e in zip(sym, [ens.get(x, "") for x in sym]):
    r = q2.get(e)
    rows.append(dict(symbol=g, ensg=e, stringId=(r or {}).get("stringId"), preferredName=(r or {}).get("preferredName")))
mp = pd.DataFrame(rows)
print("unmapped", mp.stringId.isna().sum(), mp[mp.stringId.isna()].symbol.tolist()[:10])
print(mp[mp.symbol.isin(["VDR", "BMAL1", "DRC5", "CFAP251"])].to_string(index=False))
mp.to_csv(D + r"\string_id_map_389.csv", index=False)

# ---- network at 0.4 ----
sid2sym = dict(zip(mp.stringId.dropna(), mp.symbol))
sids = mp.stringId.dropna().tolist()

def get_network(score):
    txt = post("https://string-db.org/api/tsv/network",
               {"identifiers": "\r".join(sids), "species": 9606, "required_score": score,
                "caller_identity": "pfos_network_toxicology_revision"}).decode()
    df = pd.read_csv(io.StringIO(txt), sep="\t")
    return df

for score in (400, 700):
    e = get_network(score)
    e["symA"] = e["stringId_A"].map(sid2sym); e["symB"] = e["stringId_B"].map(sid2sym)
    print(score, "edges", len(e), "unmapped", e.symA.isna().sum())
    e[["symA", "symB", "score"]].rename(columns={"symA": "preferredName_A", "symB": "preferredName_B"}).to_csv(
        D + r"\string_edges_%d_v2.csv" % score, index=False)
