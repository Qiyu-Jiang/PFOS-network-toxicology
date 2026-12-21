# -*- coding: utf-8 -*-
"""Build Supplementary Table S10 (subtype + composition sensitivity) and v2 note."""
import re, warnings
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings("ignore")

DATA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data"
OUT = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
GENES = ["REC8", "DNAH1", "GAPDHS", "COX6B2", "OSBP2", "ACE", "CXXC1", "PARK7", "NOS1", "KIRREL3"]

df = pd.read_csv(DATA + r"\gemma_expr.tsv", sep="\t", comment="#", low_memory=False)
smp = list(df.columns[6:])
short = {c: re.search(r"Name=(.*)$", c).group(1) for c in smp}
df = df.dropna(subset=["GeneSymbol"]).copy()
df["_m"] = df[smp].mean(axis=1)
best = df.sort_values("_m", ascending=False).drop_duplicates("GeneSymbol").set_index("GeneSymbol")[smp]
lab = pd.Series({c: ("control" if short[c].startswith("control") else short[c].split("_")[1]) for c in smp})
is_noa = (lab.values != "control")
MARK = ["DAZL", "DDX4", "SYCP1", "SYCP3", "PRM1", "TNP1", "TNP2", "PGK2", "OAZ3", "SPATA16",
        "HORMAD1", "MAEL", "TEX14", "ACR"]   # 14 markers actually present (SYCE1 absent from matrix)
z = best.loc[[g for g in MARK if g in best.index]].apply(lambda r: (r - r.mean()) / r.std(ddof=1), axis=1)
score = z.mean(axis=0).values

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); prev = 1.0
    for i in range(n - 1, -1, -1):
        prev = min(prev, p[o[i]] * n / (i + 1)); q[o[i]] = prev
    return q

sub = ["SCOS", "MEI", "POST", "PRE"]
res = []
for g in GENES:
    v = best.loc[g].values.astype(float)
    r = {"gene": g, "control_mean": round(v[~is_noa].mean(), 3), "n_control": int((~is_noa).sum())}
    for st in sub:
        m = (lab.values == st)
        r[st + "_n"] = int(m.sum()); r[st + "_mean"] = round(v[m].mean(), 3)
        r[st + "_delta"] = round(v[m].mean() - v[~is_noa].mean(), 3)
        r[st + "_p"] = None
    res.append(r)
R = pd.DataFrame(res)
# BH across the 12 tests (4 panel genes x 3 subtypes with n>=3)
ps = []
for i, g in enumerate(GENES[:4]):
    v = best.loc[g].values.astype(float)
    for st in ["SCOS", "MEI", "POST"]:
        p = stats.ttest_ind(v[lab.values == st], v[~is_noa], equal_var=False).pvalue
        ps.append((g, st, p))
ps = pd.DataFrame(ps, columns=["gene", "subtype", "p"])
ps["q"] = bh(ps["p"].values)
for _, row in ps.iterrows():
    R.loc[R.gene == row.gene, row.subtype + "_p"] = float("%.4g" % row.p)
    R.loc[R.gene == row.gene, row.subtype + "_q"] = float("%.4g" % row.q)

# HC1-adjusted p and correlations; SCOS-excluded sensitivity
X = np.column_stack([np.ones_like(score), is_noa.astype(float), score])
XtX_inv = np.linalg.inv(X.T @ X); n = len(score)
hc1, r_all, r_noa, sens = {}, {}, {}, {}
m_no = is_noa & (lab.values != "SCOS")
for g in GENES:
    y = best.loc[g].values.astype(float)
    b = XtX_inv @ X.T @ y; e = y - X @ b
    V = XtX_inv @ ((X * e[:, None] ** 2).T @ X) @ XtX_inv * (n / (n - 3))
    hc1[g] = float("%.3g" % (2 * stats.t.sf(abs(b[1] / np.sqrt(V[1, 1])), n - 3)))
    r_all[g] = round(float(np.corrcoef(y, score)[0, 1]), 2)
    r_noa[g] = round(float(np.corrcoef(y[is_noa], score[is_noa])[0, 1]), 2)
    a, c = y[m_no], y[~is_noa]
    sens[g] = (round(float(a.mean() - c.mean()), 2), float("%.3g" % stats.ttest_ind(a, c, equal_var=False).pvalue))
R["p_HC1_NOA_coef"] = R.gene.map(hc1)
R["r_germcell_all"] = R.gene.map(r_all)
R["r_germcell_NOA"] = R.gene.map(r_noa)
R["SCOSexcl_delta"] = R.gene.map(lambda g: sens[g][0])
R["SCOSexcl_p"] = R.gene.map(lambda g: sens[g][1])
R.to_csv(OUT + r"\TableS10_subtype_composition.csv", index=False, encoding="utf-8-sig")
print(R[["gene", "control_mean", "SCOS_delta", "SCOS_p", "SCOS_q", "MEI_delta", "MEI_p", "MEI_q",
         "POST_delta", "POST_p", "POST_q", "PRE_delta", "p_HC1_NOA_coef", "r_germcell_all",
         "SCOSexcl_delta", "SCOSexcl_p"]].to_string(index=False))
print("\n已写出 TableS10_subtype_composition.csv")
