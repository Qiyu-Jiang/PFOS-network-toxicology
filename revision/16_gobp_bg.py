# -*- coding: utf-8 -*-
import numpy as np, pandas as pd
from scipy import stats

lib = {}
for line in open(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\gobp_lib.txt", encoding="utf-8"):
    p = line.rstrip("\n").split("\t")
    g = {x.strip() for x in p[2:] if x.strip()}
    if g:
        lib[p[0].strip()] = g
allg = set().union(*lib.values())
print("GOBP terms", len(lib), "genes", len(allg))

s1 = pd.read_excel(r"D:\openclaw-autoclaw\workspace\DELIVERY\Supplementary_Tables_PLOS_fixed.xlsx", sheet_name="S1_Intersection")
q = {str(x) for x in s1.GeneSymbol}.intersection(allg)
ctd = pd.read_csv(r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload\data\CTD_annotated_summary.csv")
pf = set(ctd.loc[ctd.human_sym == True, "SYM"].astype(str)).union(
    {"F2", "NR1H4", "CES1", "CES2", "FAAH", "EPHX2", "CA1", "CA2", "INPP5A", "AR", "ENPEP"})
print("query genes in GOBP library:", len(q), "| PFOS targets:", len(pf))

def run(bg):
    rows = []
    for t, g in lib.items():
        gu = g.intersection(bg)
        M = len(gu); k = len(q.intersection(gu))
        if k < 2 or M < 5:
            continue
        p = stats.hypergeom.sf(k - 1, len(bg), M, len(q))
        rows.append((t, k, M, p))
    r = pd.DataFrame(rows, columns=["term", "k", "M", "p"]).sort_values("p").reset_index(drop=True)
    pv = r.p.values; n = len(pv); qv = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, pv[i] * n / (i + 1)); qv[i] = prev
    r["FDR"] = qv
    return r

for label, bg, tag in [("8,788 PFOS targets", pf.intersection(allg), "8788bg"),
                       ("library (all GOBP genes)", allg, "libbg")]:
    r = run(bg)
    print("\n%s: n_bg=%d | terms FDR<0.05: %d" % (label, len(bg), (r.FDR < 0.05).sum()))
    print(r.head(8).to_string(index=False, float_format=lambda x: "%.2g" % x))
    r.to_csv(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\gobp_enrich_%s.csv" % tag, index=False)
