# -*- coding: utf-8 -*-
"""R1-1 / R2-4 first pass: histological subtype counts, subtype-stratified
comparison of the four panel genes, and a germ-cell-content proxy adjustment."""
import re, json
import numpy as np, warnings
warnings.filterwarnings('ignore')
import pandas as pd
from scipy import stats

DATA = r"D:\openclaw-autoclaw\workspace\.openclaw\tmp\pfos_verify\data"
OUT = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
GENE = ["REC8", "DNAH1", "GAPDHS", "COX6B2", "OSBP2", "ACE", "CXXC1", "PARK7", "NOS1", "KIRREL3"]

df = pd.read_csv(DATA + r"\gemma_expr.tsv", sep="\t", comment="#", low_memory=False)
smp = list(df.columns[6:])   # 0 Probe,1 Sequence,2 GeneSymbol,3 GeneName,4 GemmaId,5 NCBIid
wide = df.copy()

# ---- probe -> gene: keep the probe with the highest mean expression ----
expr_cols = smp
wide["_mean"] = wide[expr_cols].mean(axis=1)
wide = wide.dropna(subset=["GeneSymbol"])
best = wide.sort_values("_mean", ascending=False).drop_duplicates("GeneSymbol").set_index("GeneSymbol")

# ---- subtype labels from sample names ----
def sub(s):
    if s.startswith("control"): return "control"
    return s.split("_")[1]

short = {c: re.search(r"Name=(.*)$", c).group(1) for c in smp}
lab = pd.Series({c: sub(short[c]) for c in smp})
print("亚型计数:"); print(lab.value_counts().to_string())

# ---- germ-cell score: mean z-score of canonical germ-cell markers ----
MARK = ["DAZL", "DDX4", "SYCP1", "SYCP3", "PRM1", "TNP1", "TNP2", "PGK2", "OAZ3", "SPATA16",
        "HORMAD1", "MAEL", "SYCE1", "TEX14", "ACR"]
mk = [g for g in MARK if g in best.index]
z = best.loc[mk, expr_cols].apply(lambda c: (c - c.mean()) / c.std(ddof=1), axis=1)
score = z.mean(axis=0)   # per sample
print("\n用于生殖细胞评分的标记基因(%d): %s" % (len(mk), ", ".join(mk)))
print("评分按亚型均值:", score.groupby(lab).mean().round(2).to_dict())

rows = []
for g in GENE:
    if g not in best.index:
        print("缺基因:", g); continue
    v = best.loc[g, expr_cols].astype(float)
    ctrl = v[lab == "control"].values
    r = {"gene": g, "ctrl_mean": round(ctrl.mean(), 3)}
    for st in ["SCOS", "MEI", "POST", "PRE"]:
        x = v[lab == st].values
        d = x.mean() - ctrl.mean()
        p = np.nan
        if len(x) >= 3:
            p = stats.ttest_ind(x, ctrl, equal_var=False).pvalue
        r[f"{st}_n"] = len(x); r[f"{st}_mean"] = round(x.mean(), 3)
        r[f"{st}_delta"] = round(d, 3); r[f"{st}_p"] = (float(f"{p:.3g}") if not np.isnan(p) else None)
    rows.append(r)
res = pd.DataFrame(rows)
res.to_csv(OUT + r"\subtype_stratified_panel_genes.csv", index=False, encoding="utf-8-sig")
pd.set_option("display.width", 250)
print("\n=== 四个面板基因在各亚型 vs 对照（log2 表达）===")
print(res[["gene", "ctrl_mean", "SCOS_mean", "SCOS_delta", "SCOS_p", "MEI_mean", "MEI_delta", "MEI_p",
           "POST_mean", "POST_delta", "POST_p", "PRE_mean", "PRE_delta"]].to_string(index=False))

# ---- does the NOA effect survive adjustment for the germ-cell score? ----
print("\n=== 校正生殖细胞评分后的组间效应（OLS: gene ~ NOA + score）===")
out2 = []
for g in GENE[:8]:
    if g not in best.index: continue
    v = best.loc[g, expr_cols].astype(float).values
    grp = (lab.values != "control").astype(float)
    sc = score.values.astype(float)
    X = np.column_stack([np.ones_like(grp), grp, sc])
    b, *_ = np.linalg.lstsq(X, v, rcond=None)
    resid = v - X @ b
    dof = len(v) - 3
    s2 = (resid ** 2).sum() / dof
    cov = s2 * np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    tstat = b / se
    pval = 2 * stats.t.sf(np.abs(tstat), dof)
    out2.append(dict(gene=g, b_NOA=round(b[1], 3), p_NOA=float(f"{pval[1]:.3g}"),
                     b_score=round(b[2], 3), p_score=float(f"{pval[2]:.3g}")))
print(pd.DataFrame(out2).to_string(index=False))
pd.DataFrame(out2).to_csv(OUT + r"\germcell_adjusted_models.csv", index=False, encoding="utf-8-sig")
score.to_frame("germcell_score").assign(subtype=lab).to_csv(OUT + r"\germcell_score_by_sample.csv", encoding="utf-8-sig")
