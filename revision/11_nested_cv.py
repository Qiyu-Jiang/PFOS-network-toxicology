# -*- coding: utf-8 -*-
"""R2-2: nested cross-validation for the 4-gene panel.

Original (leaky) pipeline: candidate filter (genome-wide p<0.05 on all 31 samples)
-> LASSO/RF feature selection on all 31 -> LOOCV of the fixed 4 genes.

Nested version: for every outer fold the WHOLE procedure (DE filter within fold,
5-seed LASSO+RF, >=4/5 consensus rule, logistic-regression fit) is repeated using
the training samples only; the held-out sample is predicted once.
"""
import json, warnings
import numpy as np, pandas as pd
from scipy import stats
from sklearn.linear_model import LassoCV, LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, accuracy_score
warnings.filterwarnings("ignore")

BASE = r"D:\openclaw-autoclaw\workspace\DELIVERY\PFOS_repo_upload"
OUT = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
SEEDS = [0, 42, 123, 2024, 31415]
PANEL4 = ["COX6B2", "DNAH1", "GAPDHS", "REC8"]

expr = pd.read_csv(BASE + r"\data\GSE45885_expression_by_gene_gemma.csv", index_col=0)
inter389 = sorted(set(x.strip() for x in open(BASE + r"\results\intersection389_gene_list.txt")) & set(expr.index))
print("389 ∩ expr:", len(inter389))
Y = np.array([0] * 4 + [1] * 27)
E = expr.loc[inter389].T.reset_index(drop=True)          # 31 x n389
print("E:", E.shape, "| NOA", Y.sum(), "control", (Y == 0).sum())

def de_filter(Etr, ytr, alpha=0.05):
    """within-training Welch t-test on the 389 genes -> nominal p<alpha"""
    a = Etr[ytr == 1]; c = Etr[ytr == 0]
    p = stats.ttest_ind(a, c, axis=0, equal_var=False).pvalue
    p = np.nan_to_num(p, nan=1.0)
    return list(Etr.columns[p < alpha])

def panel_from_train(Etr, ytr, seeds=SEEDS, k=5):
    cand = de_filter(Etr, ytr)
    if len(cand) < 2:
        return cand, [], dict(both_freq={}, lasso={}, rf={})
    X = Etr[cand].values
    from collections import Counter
    both_f, lf, rf = Counter(), Counter(), Counter()
    nm = int(min((ytr == 0).sum(), (ytr == 1).sum()))
    ns = max(2, min(k, nm))
    for sd in seeds:
        cv = StratifiedKFold(ns, shuffle=True, random_state=sd)
        try:
            lasso = LassoCV(cv=cv, random_state=sd, max_iter=10000, n_jobs=-1).fit(X, ytr)
            ls = set(np.array(cand)[lasso.coef_ != 0])
        except Exception:
            ls = set()
        rf_m = RandomForestClassifier(n_estimators=1000, max_depth=5, random_state=sd, n_jobs=-1).fit(X, ytr)
        imp = pd.Series(rf_m.feature_importances_, index=cand)
        rs = set(imp[imp > 0.01].index)
        for g in ls: lf[g] += 1
        for g in rs: rf[g] += 1
        for g in (ls & rs): both_f[g] += 1
    if not both_f:
        return cand, [], dict(both_freq={}, lasso=dict(lf), rf=dict(rf))
    panel = [g for g, c in both_f.items() if c >= 4]
    if not panel:
        panel = sorted(both_f, key=lambda g: (-both_f[g], -lf[g], -rf[g]))[:3]
    return cand, sorted(panel), dict(both_freq=dict(both_f), lasso=dict(lf), rf=dict(rf))

# ---------- outer LOOCV ----------
probs, preds, info = [], [], []
for i in range(len(Y)):
    tr = np.ones(len(Y), bool); tr[i] = False
    Etr, ytr = E.iloc[tr], Y[tr]
    cand, panel, det = panel_from_train(Etr, ytr)
    Pi = [g for g in panel if g in E.columns]
    if len(Pi) == 0:
        prob = float(ytr.mean()); lab = int(prob > 0.5)
    else:
        clf = LogisticRegression(max_iter=5000, random_state=0).fit(Etr[Pi].values, ytr)
        prob = float(clf.predict_proba(E.iloc[[i]][Pi].values)[0, 1]); lab = int(prob >= 0.5)
    probs.append(prob); preds.append(lab)
    info.append(dict(fold=i, held_out=int(Y[i]), n_cand=len(cand), panel=Pi,
                     n_panel=len(Pi), n4=sum(g in Pi for g in PANEL4), prob=round(prob, 4), pred=lab))

pr = np.array(probs); pd_ = np.array(preds)
res = dict(loocv_nested_accuracy=float(accuracy_score(Y, pd_)),
           loocv_nested_balanced_accuracy=float(balanced_accuracy_score(Y, pd_)),
           loocv_nested_auc=float(roc_auc_score(Y, pr)),
           n=len(Y), n_correct=int((pd_ == Y).sum()),
           baseline_majority=float((Y == 1).mean()))
print("\n=== 嵌套 LOOCV（外层留一，折内重做 DE+LASSO/RF+共识+拟合）===")
for k, v in res.items(): print("  %-34s %s" % (k, round(v, 4) if isinstance(v, float) else v))

df = pd.DataFrame(info)
df.to_csv(OUT + r"\nested_loocv_folds.csv", index=False, encoding="utf-8-sig")
print("面板大小: min %d / median %.0f / max %d" % (df.n_panel.min(), df.n_panel.median(), df.n_panel.max()))
print("四个原面板基因在折内面板出现的次数（共 31 折）:")
for g in PANEL4: print("   %-7s %d" % (g, int(df.panel.str.contains(g).sum())))
print("每折面板含 4 个原基因的个数:", df.n4.value_counts().to_dict())
print("候选数（折内 p<0.05 ∩ 389）: min %d / median %.0f / max %d" % (df.n_cand.min(), df.n_cand.median(), df.n_cand.max()))
json.dump(res, open(OUT + r"\nested_cv_summary.json", "w"), indent=1)
print("\n预测: 错分 %d/%d; 对照中判对 %d/4; NOA 判对 %d/27" % (
    int((pd_ != Y).sum()), len(Y), int(pd_[Y == 0].sum()), int(pd_[Y == 1].sum())))
