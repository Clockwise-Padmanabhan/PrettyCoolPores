#!/usr/bin/env python3
"""
Venn of rhythmic genes vs genes with rhythmic AS events (Fig. 1g).
"""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn2

os.makedirs("../figures", exist_ok=True)

rhythmic = set(pd.read_csv("../results/rhythmicity/gene_rhythmicity_significant.csv")["gene_id"])
rhythmic_as = set(pd.read_excel("../data/rhythmic_AS_events.xlsx")["geneID"].dropna())
only_rhythmic = len(rhythmic - rhythmic_as)
only_as = len(rhythmic_as - rhythmic)
both = len(rhythmic & rhythmic_as)
print(f"rhythmic genes only = {only_rhythmic}, rhythmic AS only = {only_as}, both = {both}")

fig, ax = plt.subplots(figsize=(6.5, 3.8))

v = venn2(subsets=(only_rhythmic, only_as, both), set_labels=("Rhythmic genes", "Rhythmic AS events"), ax=ax,
          set_colors=("#b3b3e6", "#e8b3c2"), alpha=0.85)

for text in list(v.subset_labels) + list(v.set_labels):
    if text:
        text.set_fontsize(14)
        text.set_fontweight("bold")

# set labels above the circles, as in the manuscript figure
for label, center, radius in zip(v.set_labels, v.centers, v.radii):
    cx, cy = (center.x, center.y) if hasattr(center, "x") else center   # Point2D in matplotlib-venn >= 1.0
    label.set_position((cx, cy + radius + 0.03))
    label.set_verticalalignment("bottom")

# matplotlib_venn's auto-blend for the overlap patch washes out to near-white
# with these pastel colors, so it is set explicitly
overlap = v.get_patch_by_id("11")
if overlap:
    overlap.set_facecolor("#ceb3d4")
    overlap.set_alpha(0.85)

for patch_id in ("10", "01", "11"):
    patch = v.get_patch_by_id(patch_id)
    if patch:
        patch.set_edgecolor("black")
        patch.set_linewidth(2.5)

plt.tight_layout()
plt.savefig("../figures/Figure1g_venn.svg")
