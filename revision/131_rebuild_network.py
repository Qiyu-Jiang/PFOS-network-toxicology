# -*- coding: utf-8 -*-
"""Rebuild the STRING PPI network, topology, hubs, Louvain modules and the 0.7 sensitivity set
using Ensembl-based STRING ids (fixes the VDR -> CYP27B1 mis-resolution)."""
import io, json, urllib.parse, urllib.request
import pandas as pd, networkx as nx
import community as community_louvain

D = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
mp = pd.read_csv(D + r"\string_id_map_389.csv")

# ---- fill missing string ids where possible (fallback by symbol; manual override for VDR) ----
extra = json.load(open(D + r"\string_id_extra.json")) if __import__("os").path.exists(D + r"\string_id_extra.json") else {}
for g, sid in extra.items():
    m = mp.symbol == g
    if m.any() and not mp.loc[m, "stringId"].notna().any():
        mp.loc[m, "stringId"] = sid
        mp.loc[m, "preferredName"] = g
print("mapped", mp.stringId.notna().sum(), "of", len(mp), "| missing:", mp.loc[mp.stringId.isna(), "symbol"].tolist())
mp.to_csv(D + r"\string_id_map_389.csv", index=False)

_m2 = mp.dropna(subset=["stringId"])
sid2sym = dict(zip(_m2.stringId, _m2.symbol))
sids = mp.stringId.dropna().tolist()


def post(url, params):
    return urllib.request.urlopen(url, data=urllib.parse.urlencode(params).encode(), timeout=300).read()


def get_network(score):
    txt = post("https://string-db.org/api/tsv/network",
               {"identifiers": "\r".join(sids), "species": 9606, "required_score": score,
                "caller_identity": "pfos_network_toxicology_revision"}).decode()
    e = pd.read_csv(io.StringIO(txt), sep="\t")
    e["symA"] = e["stringId_A"].map(sid2sym); e["symB"] = e["stringId_B"].map(sid2sym)
    return e


def analyse(score, tag):
    e = get_network(score)
    print(tag, "raw edges", len(e))
    E = e[["symA", "symB", "score"]].rename(columns={"symA": "preferredName_A", "symB": "preferredName_B"})
    E.to_csv(D + r"\TableS4b_STRING_edges_%s.csv" % tag, index=False)
    G = nx.Graph(); G.add_edges_from(zip(E.preferredName_A, E.preferredName_B))
    comps = sorted(nx.connected_components(G), key=len, reverse=True)
    print(tag, "nodes", G.number_of_nodes(), "edges", G.number_of_edges(), "components", [len(c) for c in comps][:6])
    L = G.subgraph(comps[0]).copy()
    deg = dict(L.degree())
    bet = nx.betweenness_centrality(L); clo = nx.closeness_centrality(L); eig = nx.eigenvector_centrality(L, max_iter=1000)
    topo = pd.DataFrame({
        "GeneSymbol": list(L.nodes()), "Degree": [deg[n] for n in L.nodes()],
        "Betweenness": [bet[n] for n in L.nodes()],
        "Closeness": [clo[n] for n in L.nodes()],
        "Eigenvector": [eig[n] for n in L.nodes()],
    }).sort_values("Degree", ascending=False).reset_index(drop=True)
    med = topo.Degree.median(); thr = 2 * med
    topo["Hub_2xMedian"] = (topo.Degree >= thr).map({True: "Y", False: "N"})
    part = community_louvain.best_partition(L, resolution=1.0, random_state=42)
    topo["Module"] = topo.GeneSymbol.map(part)
    mods = []
    for m in sorted(set(part.values())):
        mem = [n for n, mm in part.items() if mm == m]
        sub = L.subgraph(mem)
        hub = max(mem, key=lambda n: sub.degree(n))
        mods.append(dict(module=m, size=len(mem), edges=sub.number_of_edges(), density=round(nx.density(sub), 4),
                         hub_gene=hub, genes=";".join(sorted(mem))))
    mods = pd.DataFrame(mods).sort_values("size", ascending=False).reset_index(drop=True)
    mods["louvain_label"] = mods["module"]
    mods["module"] = range(1, len(mods) + 1)
    topo["Module"] = topo.Module.map(dict(zip(mods.louvain_label, mods.module)))
    print(tag, "median deg", med, "threshold", thr, "hubs", int((topo.Degree >= thr).sum()),
          "modules", len(mods), "modularity", round(community_louvain.modularity(part, L), 4))
    topo.to_csv(D + r"\TableS4_PPI_topology_%s.csv" % tag, index=False)
    mods.to_csv(D + r"\TableS5_louvain_modules_%s.csv" % tag, index=False)
    return G, topo, mods


G4, T4, M4 = analyse(400, "v3_400")
G7, T7, M7 = analyse(700, "v3_700")
print("\ntop15 hubs 0.4:"); print(T4.head(15).to_string(index=False))
print("\nmodules 0.4:"); print(M4[["module", "size", "edges", "hub_gene"]].to_string(index=False))
