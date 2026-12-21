# -*- coding: utf-8 -*-
"""R1-3 (STRING 0.7 + 8,788 background enrichment) and R1-5/R2-9 (CTD IC sensitivity)."""
import numpy as np, pandas as pd
from scipy import stats

REPO = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload"
XL = r"D:\openclaw-autoclaw\workspace\DELIVERY\Supplementary_Tables_PLOS_fixed.xlsx"
OUT = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"

# ---------------- A. STRING 0.7 ----------------
e = pd.read_csv(REPO + r"\results\TableS4b_STRING_edges.csv")
print("edges (score>=0.4):", len(e), "| >=0.7:", (e["score"] >= 0.7).sum())
e7 = e[e.score >= 0.7].copy()
deg7 = pd.concat([e7.preferredName_A, e7.preferredName_B]).value_counts()
t4 = pd.read_csv(REPO + r"\results\TableS4_PPI_topology.csv")
print("0.4 topology cols:", list(t4.columns), t4.shape)
hub4 = set(t4.loc[t4["Hub_2xMedian"].astype(str).str.upper().isin(["TRUE", "YES", "1", "Y"]), "GeneSymbol"])
print("hubs at 0.4:", len(hub4))
print("0.7 network: nodes %d, edges %d, median degree %.1f, max degree %d" % (
    len(deg7), len(e7), deg7.median(), deg7.max()))
thr7 = 2 * deg7.median()
hub7 = set(deg7[deg7 >= thr7].index)
print("hub threshold at 0.7 (2x median = %.0f): %d hubs" % (thr7, len(hub7)))
print("  of the 107 original hubs: still in 0.7 network %d, still hubs %d" % (
    len(hub4 & set(deg7.index)), len(hub4 & hub7)))
print("  top 15 by degree at 0.7:", deg7.head(15).to_dict())
print("  four panel genes degrees at 0.7:", {g: int(deg7.get(g, 0)) for g in ["REC8", "DNAH1", "GAPDHS", "COX6B2"]})
s1 = pd.read_excel(XL, sheet_name="S1_Intersection")
inter = set(s1["GeneSymbol"].astype(str))
print("  389 genes with >=1 edge at 0.7:", len(inter & set(deg7.index)), "/", len(inter))
print("  389 genes present at 0.4:", len(inter & set(t4["GeneSymbol"].astype(str))), "/", len(inter))

# ---------------- B. enrichment with the 8,788 background ----------------
ctd = pd.read_csv(REPO + r"\data\CTD_annotated_summary.csv")
pfos = set(ctd.loc[ctd["human_sym"] == True, "SYM"].astype(str)) | {"F2", "NR1H4", "CES1", "CES2", "FAAH", "EPHX2", "CA1", "CA2", "INPP5A", "AR", "ENPEP"}
print("\nPFOS target set (CTD human 8,787 + STP 11):", len(pfos))
lib = {}
for line in open(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\kegg_lib.txt", encoding="utf-8"):
    p = line.rstrip("\n").split("\t")
    term = p[0].strip(); genes = {g.strip() for g in p[2:] if g.strip()}
    if genes: lib[term] = genes
libgenes = set().union(*lib.values())
print("KEGG library: %d terms, %d genes" % (len(lib), len(libgenes)))

def enrich(query, N, universe_in_lib):
    rows = []
    q = query & libgenes
    for term, gs in lib.items():
        gs_u = gs & universe_in_lib
        M = len(gs_u); k = len(q & gs_u); n = len(q)
        if k == 0 or M == 0: continue
        p = stats.hypergeom.sf(k - 1, len(universe_in_lib), M, n)
        rows.append(dict(term=term, k=k, M=M, n=n, N=len(universe_in_lib), p=p))
    r = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
    pv = r["p"].values; n = len(pv); q = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, pv[i] * n / (i + 1)); q[i] = prev
    r["FDR"] = q
    return r

q389 = inter & libgenes
r_genome = enrich(inter, 20000, libgenes)
r_pfos = enrich(inter, 8788, (pfos & libgenes))
print("\n== 389-gene enrichment: genome/library background vs 8,788-PFOS background ==")
print("genes in list (in library):", len(q389))
cmp = (r_genome[["term", "k", "FDR"]].rename(columns={"FDR": "FDR_lib"})
       .merge(r_pfos[["term", "k", "FDR"]].rename(columns={"FDR": "FDR_8788", "k": "k2"}), on="term", how="outer"))
print("\ntop 10 with 8,788 background:")
print(r_pfos.head(10)[["term", "k", "M", "n", "p", "FDR"]].to_string(index=False, float_format=lambda x: "%.3g" % x))
print("\ntop 10 with library background:")
print(r_genome.head(10)[["term", "k", "M", "n", "p", "FDR"]].to_string(index=False, float_format=lambda x: "%.3g" % x))
print("\nn terms FDR<0.05: 8,788 bg %d | lib bg %d" % ((r_pfos.FDR < 0.05).sum(), (r_genome.FDR < 0.05).sum()))
keep = r_genome.head(8).term.tolist()
print("\nsame terms, both backgrounds:")
print(cmp[cmp.term.isin(keep)].to_string(index=False, float_format=lambda x: "%.3g" % x))
r_pfos.to_csv(OUT + r"\kegg_enrich_8788bg.csv", index=False)
r_genome.to_csv(OUT + r"\kegg_enrich_libbg.csv", index=False)

# ---------------- C. CTD IC sensitivity ----------------
print("\n== CTD interaction-count sensitivity ==")
ic = pd.to_numeric(s1["CTD_InteractionCount"], errors="coerce")
print("389 genes IC: median %.1f, mean %.2f, max %.0f | IC=1: %d, IC>=2: %d" % (
    ic.median(), ic.mean(), ic.max(), (ic == 1).sum(), (ic >= 2).sum()))
print("IC>=5 among 389:", int((ic >= 5).sum()), "| >=10:", int((ic >= 10).sum()))
for g in ["REC8", "DNAH1", "GAPDHS", "COX6B2"]:
    print("   panel %-7s IC=%s" % (g, s1.loc[s1.GeneSymbol == g, "CTD_InteractionCount"].values))
import json as _json
j = _json.load(open(REPO + r"\results\ml_routeA_frozen.json"))
cand = pd.DataFrame({"gene": j["candidates"]}).merge(s1[["GeneSymbol", "CTD_InteractionCount"]], left_on="gene", right_on="GeneSymbol", how="left")
icc = pd.to_numeric(cand["CTD_InteractionCount"], errors="coerce")
print("140 candidates IC: median %.1f | IC>=5: %d" % (icc.median(), (icc >= 5).sum()))
print("CTD human targets by IC threshold:")
h = ctd[ctd["human_sym"] == True]
for thr in [1, 2, 5, 10, 20, 50]:
    print("   IC>=%-3d %5d  (%.1f%% of 8,787)" % (thr, (h["IC"] >= thr).sum(), 100 * (h["IC"] >= thr).mean()))
print("389 with STP only (exclude CTD):", int((s1["PFOS_SwissTargetPrediction"].astype(str) == "Y").sum()))
print("389 IC>=5 AND still in 140 candidates:", int(((icc >= 5)).sum()))
