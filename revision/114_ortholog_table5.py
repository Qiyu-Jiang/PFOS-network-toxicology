# -*- coding: utf-8 -*-
"""Build the orthologue-based Table 5 and the testable-set statistics."""
import pandas as pd, numpy as np

D = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
orth = pd.read_csv(D + r"\orthologs_389_fast.csv")
lim = pd.read_csv(D + r"\medaka_limma_exposedVs0.csv").set_index("ENSEMBL")

orth["in_expr"] = orth.medaka.isin(lim.index)
print("ortholog rows", len(orth), "| in expression table:", int(orth.in_expr.sum()))

# human genes with >=1 expressed ortholog
with_orth = set(orth.loc[orth.in_expr, "symbol"].unique())
print("testable human genes (>=1 ortholog in expr):", len(with_orth))
print("genes with ortholog but none expressed:",
      orth.loc[orth.medaka.notna() & ~orth.in_expr, "symbol"].nunique())

# nominal significance: any expressed ortholog P<0.05
o = orth[orth.in_expr].copy()
o["P"] = o.medaka.map(lim["P.Value"]); o["adjP"] = o.medaka.map(lim["adj.P.Val"]); o["lfc"] = o.medaka.map(lim["logFC"])
sig_gene = el = o.groupby("symbol").apply(lambda d: (d.P < 0.05).any(), include_groups=False)
print("testable:", len(with_orth), "| nominal sig genes (any ortholog):", int(sig_gene.sum()),
      "| expected", round(0.05 * len(with_orth), 1))
print("min adjP among testable:", round(o.adjP.min(), 3))

# per-gene table (for 10 genes of interest)
GOI = ["REC8", "DNAH1", "GAPDHS", "COX6B2", "OSBP2", "ACE", "CXXC1", "PARK7", "NOS1", "KIRREL3"]
human_lfc = {"REC8": -1.346, "DNAH1": -1.454, "GAPDHS": -2.814, "COX6B2": -1.509, "OSBP2": -1.224,
             "ACE": -0.852, "CXXC1": -0.535, "PARK7": 0.399, "NOS1": -0.655, "KIRREL3": 0.173}
tier = {"REC8": "Consensus", "DNAH1": "Consensus", "GAPDHS": "Consensus", "COX6B2": "Consensus",
        "OSBP2": "Network-prioritized", "ACE": "Network-prioritized", "CXXC1": "Network-prioritized",
        "PARK7": "Excluded", "NOS1": "Excluded", "KIRREL3": "Excluded"}
rows = []
for g in GOI:
    d = o[o.symbol == g]
    if d.empty:
        rows.append(dict(Gene=g, Tier=tier[g], Orthologues="none", Medaka_log2FC="—", Medaka_adjP="—",
                         NOA_log2FC=human_lfc[g], Direction="No orthologue"))
        continue
    vals = list(zip(d.medaka, d.lfc.round(2), d.adjP.round(2)))
    lfcs = d.lfc.values
    if len(lfcs) == 1:
        dr = "Concordant" if np.sign(lfcs[0]) == np.sign(human_lfc[g]) else "Discordant"
    else:
        same = np.sign(lfcs) == np.sign(human_lfc[g])
        dr = "Concordant" if same.all() else ("Discordant" if not same.any() else "Mixed")
    rows.append(dict(Gene=g, Tier=tier[g], Orthologues="; ".join(d.medaka),
                     Medaka_log2FC="; ".join("%.2f" % v[1] for v in vals),
                     Medaka_adjP="; ".join("%.2f" % v[2] for v in vals),
                     NOA_log2FC=human_lfc[g], Direction=dr + " (n.s.)" if (d.adjP >= 0.05).all() else dr))
t5 = pd.DataFrame(rows)
t5.to_csv(D + r"\Table5_ortholog_v16.csv", index=False)
print(t5.to_string(index=False))

# full testable list for S3c
lst = o.groupby("symbol").agg(n_orth=("medaka", "size"), orthologues=("medaka", lambda x: ";".join(x)),
                              lfc=("lfc", lambda x: ";".join("%.2f" % v for v in x)),
                              adjP=("adjP", lambda x: ";".join("%.2f" % v for v in x)),
                              minP=("P", "min")).reset_index()
lst["nominal_sig"] = lst.minP < 0.05
lst.to_csv(D + r"\S3c_testable_orthologues.csv", index=False)
print("S3c rows", len(lst), "sig", int(lst.nominal_sig.sum()))
print("old-rule sig 24 vs new-rule", int(lst.nominal_sig.sum()))
