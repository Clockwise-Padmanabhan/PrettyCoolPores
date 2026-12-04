#!/usr/bin/env python3
"""
Fig. S14: (a) gene-level DE volcano with shrunken log2FC and (b) differential splicing
dPSI volcano, Srsf3-KO vs control hepatocytes (GSE133398).
"""
import os, re, glob
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from adjustText import adjust_text

OUT = "../figures"
OUT_DATA = "../results/GSE133398"
SUPPA_DIR = "../results/GSE133398/suppa/diff"
os.makedirs(OUT, exist_ok=True)
os.makedirs(OUT_DATA, exist_ok=True)

matplotlib.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 9,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": True, "axes.spines.bottom": True,
    "axes.edgecolor": "#AAAAAA", "axes.linewidth": 0.7, "axes.grid": False, "figure.facecolor": "white",
    "axes.facecolor": "white", "xtick.color": "#444444", "ytick.color": "#444444",
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.labelsize": 8, "axes.labelcolor": "#222222",
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
})

ADJ = dict(expand=(2.8, 3.2), force_text=(1.8, 2.8), force_points=(1.3, 1.3),
           arrowprops=dict(arrowstyle="-", color="#888888", lw=0.5, shrinkA=3, shrinkB=3))


def save_both(fig, name):
    for ext in ["svg", "png"]:
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), format=ext, bbox_inches="tight",
                    dpi=300 if ext == "png" else None)
    plt.close(fig)
    print(f"  Saved: {name}.svg / .png")


def load_suppa_dir(dirpath, pattern):
    dfs = []
    for f in sorted(glob.glob(os.path.join(dirpath, pattern))):
        base = os.path.basename(f)
        etype = re.sub(r"^(diff_|res_)", "", base)
        etype = re.sub(r"(_strict)?\.dpsi\.temp\.0$", "", etype)
        df = pd.read_csv(f, sep="\t", index_col=0, header=0)
        df.columns = ["dPSI", "pval"]
        df["event_type"] = etype
        df = df.dropna()  # events with p = 0 are kept
        dfs.append(df)
    return pd.concat(dfs)


print("\n=== S14a: DE volcano, gene level, shrunken log2FC ===")
de = pd.read_csv(os.path.join(OUT_DATA, "deseq2_GSE133398.tsv"), sep="\t", index_col=0)  # from deseq2_GSE133398.R
de.index.name = "gene_id"
de = de.dropna(subset=["log2FoldChange", "padj"])
de = de[de["padj"] > 0]
de["neg_log10_padj"] = -np.log10(de["padj"])
de["category"] = "ns"
de.loc[(de.log2FoldChange > 0.5) & (de.padj < 0.05), "category"] = "up"
de.loc[(de.log2FoldChange < -0.5) & (de.padj < 0.05), "category"] = "down"

fig, ax = plt.subplots(figsize=(4.6, 4.2))
ns_mask = de["category"] == "ns"
ax.scatter(de.loc[ns_mask, "log2FoldChange"], de.loc[ns_mask, "neg_log10_padj"],
           c="#CCCCCC", s=3, alpha=0.3, linewidths=0, zorder=1, rasterized=True)
up_mask = de["category"] == "up"
ax.scatter(de.loc[up_mask, "log2FoldChange"], de.loc[up_mask, "neg_log10_padj"],
           c="#D55E00", s=10, alpha=0.85, linewidths=0, zorder=2)
dn_mask = de["category"] == "down"
ax.scatter(de.loc[dn_mask, "log2FoldChange"], de.loc[dn_mask, "neg_log10_padj"],
           c="#0072B2", s=10, alpha=0.85, linewidths=0, zorder=2)
ax.axvline(0.5, color="#BBBBBB", ls="--", lw=0.7)
ax.axvline(-0.5, color="#BBBBBB", ls="--", lw=0.7)
ax.axhline(-np.log10(0.05), color="#BBBBBB", ls="--", lw=0.7)
# label the genes cited in the Discussion
LABEL_GENES = ["Rorc", "Fasn", "Cyp2b10", "Lpin2", "Apoa4", "Gstm2"]
top_sig = de[de.gene_name.isin(LABEL_GENES)]
texts = []
for gid, row in top_sig.iterrows():
    col = "#D55E00" if row.category == "up" else "#0072B2"
    ax.scatter(row.log2FoldChange, row.neg_log10_padj, c=col, s=25, zorder=5, edgecolors="black", linewidths=0.5)
    texts.append(ax.text(row.log2FoldChange, row.neg_log10_padj, row.gene_name, fontsize=6, fontstyle="italic"))
ax.set_ylim(0, de["neg_log10_padj"].max() * 1.12)
adjust_text(texts, ax=ax, **ADJ)
ax.set_xlabel("log$_2$FC, shrunken (Srsf3-KO / control)")
ax.set_ylabel("−log$_{10}$(padj)")
save_both(fig, "FigureS14a_DE_volcano")
print(f"  Significant: {(de.category != 'ns').sum()} "
      f"(up={(de.category == 'up').sum()}, down={(de.category == 'down').sum()})")


print("\n=== S14b: splicing dPSI volcano ===")
dpsi = load_suppa_dir(SUPPA_DIR, "diff_*_strict.dpsi.temp.0")
# SUPPA dPSI = mean(KO) - mean(control), although its column header reads "WT-KO"
min_p = dpsi.loc[dpsi.pval > 0, "pval"].min()
dpsi["neg_log10_p"] = -np.log10(dpsi["pval"].clip(lower=min_p / 2))  # p = 0 drawn at half the smallest p
dpsi["sig"] = (dpsi["dPSI"].abs() > 0.1) & (dpsi["pval"] < 0.05)

EVENT_COLORS = {"A3": "#E69F00", "A5": "#56B4E9", "AF": "#009E73", "AL": "#F0E442",
                "MX": "#0072B2", "RI": "#D55E00", "SE": "#CC79A7"}
counts = dpsi[dpsi["sig"]]["event_type"].value_counts()

fig, ax = plt.subplots(figsize=(5.2, 3.8))
ns = dpsi[~dpsi["sig"]]
ax.scatter(ns["dPSI"], ns["neg_log10_p"], c="#CCCCCC", s=4, alpha=0.4, linewidths=0, zorder=1, rasterized=True)
for etype in counts.sort_values(ascending=False).index:
    sub = dpsi[dpsi["sig"] & (dpsi["event_type"] == etype)]
    ax.scatter(sub["dPSI"], sub["neg_log10_p"], c=EVENT_COLORS[etype], s=14, alpha=0.9,
               linewidths=0, zorder=2, label=f"{etype} = {counts[etype]}")
ax.axvline(0.1, color="#BBBBBB", ls="--", lw=0.7)
ax.axvline(-0.1, color="#BBBBBB", ls="--", lw=0.7)
ax.axhline(-np.log10(0.05), color="#BBBBBB", ls="--", lw=0.7)
ax.set_xlabel("ΔPSI (Srsf3-KO − control)")
ax.set_ylabel("−log$_{10}$(p)")
ax.legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(1.02, 1.0),
          markerscale=1.3, handletextpad=0.5, borderaxespad=0)
save_both(fig, "FigureS14b_dPSI_volcano")
dpsi.to_csv(os.path.join(OUT_DATA, "FigureS14b_splicing_events.tsv"), sep="\t", index_label="event_id")
