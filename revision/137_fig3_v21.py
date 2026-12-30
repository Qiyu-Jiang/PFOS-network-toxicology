# -*- coding: utf-8 -*-
"""Fig 3 v21: PPI topology (top 25 hubs) + Louvain modules, rebuilt from the Ensembl-ID network."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd, tifffile

D = r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12"
t = pd.read_csv(D + r"\TableS4_PPI_topology_v3_400.csv")
m = pd.read_csv(D + r"\TableS5_louvain_modules_v3_400.csv")

plt.rcParams.update({"font.family": "Arial", "font.size": 8, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})
fig = plt.figure(figsize=(5.85, 5.0))
gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.55, left=0.13, right=0.97, top=0.92, bottom=0.12)

# --- Panel A: top 25 hubs ---
ax = fig.add_subplot(gs[0, 0])
top = t.head(25).iloc[::-1]
y = np.arange(len(top))
ax.barh(y, top.Degree.values, height=0.72, color="#2E6DA4", edgecolor="none")
ax.axvline(16, color="#B03A26", ls="--", lw=0.8)
ax.set_yticks(y); ax.set_yticklabels(top.GeneSymbol.values, fontsize=7)
ax.set_xlabel("Degree", fontsize=8)
ax.set_xlim(0, 135); ax.set_ylim(-0.6, 25.9)
ax.tick_params(axis="x", labelsize=7)
ax.set_title("A  Top 25 hub genes", loc="left", fontsize=8.5, fontweight="bold")
for yy, dg in zip(y, top.Degree.values):
    ax.text(dg + 2, yy, str(dg), va="center", ha="left", fontsize=6.5)
ax.text(19, 24.9, "hub threshold (degree ≥ 16)", color="#B03A26", fontsize=6.2, va="center")

# --- Panel B: modules ---
ax2 = fig.add_subplot(gs[0, 1])
mm = m.sort_values("size").iloc[::-1]
y2 = np.arange(len(mm))
ax2.barh(y2, mm["size"].values, height=0.68, color="#4C8C5A", edgecolor="none")
ax2.set_yticks(y2); ax2.set_yticklabels(["M%d" % v for v in mm.module], fontsize=7)
ax2.set_xlabel("Module size (genes)", fontsize=8)
ax2.set_xlim(0, 110)
ax2.tick_params(axis="x", labelsize=7)
ax2.set_title("B  Louvain modules", loc="left", fontsize=8.5, fontweight="bold")
for yy, sz, hb in zip(y2, mm["size"].values, mm.hub_gene.values):
    ax2.text(sz + 2, yy, "%d (%s)" % (sz, hb), va="center", ha="left", fontsize=6.5)

fig.savefig(D + r"\Fig3_v21.png", dpi=300)
a = plt.imread(D + r"\Fig3_v21.png")
tifffile.imwrite(D + r"\Fig3_v21.tif", (a[..., :3] * 255).astype("uint8"), photometric="rgb",
                 compression="lzw", resolution=(300, 300), resolutionunit="INCH")
print("saved Fig3_v21", a.shape)
