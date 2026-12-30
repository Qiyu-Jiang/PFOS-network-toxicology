# -*- coding: utf-8 -*-
"""Fig 7 v16: orthologue-based cross-species comparison (Ensembl Compara orthologues only)."""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Patch
import tifffile

D = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
t5 = pd.read_csv(D + r"\Table5_ortholog_v16.csv")
t5["human"] = pd.to_numeric(t5["NOA_log2FC"])
order = list(t5["Gene"])
rows = []
for g in order:
    r = t5.loc[t5.Gene == g].iloc[0]
    if r.Direction == "No orthologue":
        med = []
    else:
        med = [float(v) for v in str(r["Medaka_log2FC"]).split(";")]
    rows.append((g, float(r.human), med, r.Direction))

fig, ax = plt.subplots(figsize=(5.85, 6.6), dpi=300)
h = 0.36
y = np.arange(len(rows))[::-1]
for i, (g, hum, med, dr) in enumerate(rows):
    ax.barh(y[i] + h / 2, hum, height=h, color="#C0392B")
    ax.text(hum + (0.25 if hum > 0 else -0.25), y[i] + h / 2, "%.2f" % hum, va="center",
            ha="left" if hum > 0 else "right", fontsize=7.5,
            path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])
    if not med:
        ax.text(0.12, y[i] - h / 2, "no orthologue", va="center", ha="left", fontsize=7.2,
                style="italic", color="0.35")
        continue
    n = len(med)
    width = h / max(n, 1) * 0.9
    for k, v in enumerate(med):
        yy = y[i] - h / 2 - 0.05 + (k - (n - 1) / 2) * width
        ax.barh(yy, v, height=width * 0.92, color="#2E86C1")
        ax.text(v + (0.25 if v > 0 else -0.25), yy, "%.2f" % v, va="center",
                ha="left" if v > 0 else "right", fontsize=7,
                path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])
ax.axvline(0, color="k", lw=0.8)
ax.set_yticks(y)
ax.set_yticklabels(["%s (%s)" % (g, d) for g, _, _, d in rows], fontsize=7.8)
ax.tick_params(axis="x", labelsize=7.5)
ax.set_xlabel("log$_2$ fold change", fontsize=8.5)
ax.set_xlim(-3.95, 1.75)
ax.spines[["top", "right"]].set_visible(False)
ax.legend(handles=[Patch(color="#C0392B", label="human NOA (GSE45885)"),
                   Patch(color="#2E86C1", label="medaka orthologue(s), PFOS vs 0 (limma)")],
          fontsize=7.2, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=1, frameon=False)
plt.tight_layout()
fig.savefig(D + r"\Fig7_585.png", dpi=300)
a = plt.imread(D + r"\Fig7_585.png")
tifffile.imwrite(D + r"\Fig7_585.tif", (a[..., :3] * 255).astype("uint8"), photometric="rgb",
                 compression="lzw", resolution=(300, 300), resolutionunit="INCH")
print("saved Fig7_585 (orthologue version)")
