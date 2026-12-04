#!/usr/bin/env python3
"""
Venn of differentially expressed vs differentially spliced genes, WT CT8 vs CT20 (Fig. S7a).
DE: transcripts with padj < 0.05 and |log2FC| > 1.5 (deseq2_ct8_ct20.R).
DS: canonical AS events (SE, MX, RI, A5, A3) with |dPSI| > 0.1 and p < 0.05 (diff_splicing_ct8_ct20.sh).
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib_venn import venn2

RESULTS_DIR = Path("../results/ct8_vs_ct20")
FIG_DIR = Path("../figures")
FIG_DIR.mkdir(parents=True, exist_ok=True)
TX2GENE = "../data/tx2gene_transcriptome_productivity.tsv"

DPSI_CUTOFF = 0.1
PVAL_CUTOFF = 0.05
LOG2FC_CUTOFF = 1.5
FDR_CUTOFF = 0.05
EVENT_TYPES = ["SE", "MX", "RI", "A5", "A3"]  # AF/AL excluded

plt.rcParams.update({
    "font.weight": "bold",
    "axes.labelweight": "bold",
    "axes.titleweight": "bold",
    "axes.linewidth": 1.6,
})


def load_de_results() -> pd.DataFrame:
    return pd.read_csv(RESULTS_DIR / "deseq2_ct8_vs_ct20.csv")


def load_splicing_events() -> pd.DataFrame:
    frames = []
    for et in EVENT_TYPES:
        path = RESULTS_DIR / "diff" / f"diff_{et}.dpsi.temp.0"
        df = pd.read_csv(path, sep="\t", header=None, names=["event_id", "dpsi", "pval"], skiprows=1)
        df["event_type"] = et
        frames.append(df)
    out = pd.concat(frames, ignore_index=True)
    out["gene_id"] = out["event_id"].str.split(";").str[0]
    out["dpsi"] = pd.to_numeric(out["dpsi"], errors="coerce")
    out["pval"] = pd.to_numeric(out["pval"], errors="coerce")
    return out.dropna(subset=["dpsi", "pval"])


def main():
    names = pd.read_csv(TX2GENE, sep="\t", header=None, usecols=[1, 2], names=["gene_id", "gene_name"])
    names = names.drop_duplicates("gene_id")

    de = load_de_results()
    de_valid = de.dropna(subset=["padj"])
    events = load_splicing_events()

    de_sig = de_valid[(de_valid["log2FoldChange"].abs() > LOG2FC_CUTOFF) & (de_valid["padj"] < FDR_CUTOFF)]
    ds_sig = events[(events["dpsi"].abs() > DPSI_CUTOFF) & (events["pval"] < PVAL_CUTOFF)]
    de_sig_genes = set(de_sig["gene_id"].dropna())
    splice_sig_genes = set(ds_sig["gene_id"].unique())
    overlap = de_sig_genes & splice_sig_genes
    print(f"Venn: DE-only={len(de_sig_genes - splice_sig_genes)}, "
          f"overlap={len(overlap)}, splice-only={len(splice_sig_genes - de_sig_genes)}")

    # tables behind the Venn (source data); dPSI = CT20 - CT8, log2FC = CT20 / CT8
    de_sig.merge(names, on="gene_id", how="left").to_csv(RESULTS_DIR / "FigureS7a_DE_transcripts.csv", index=False)
    ds_sig.merge(names, on="gene_id", how="left").to_csv(RESULTS_DIR / "FigureS7a_DS_events.csv", index=False)

    fig, ax = plt.subplots(figsize=(3.0, 3.0))
    v = venn2(subsets=(len(de_sig_genes - splice_sig_genes), len(splice_sig_genes - de_sig_genes), len(overlap)),
              set_labels=("Differentially\nexpressed", "Differentially\nspliced"), ax=ax,
              set_colors=("#822d30", "#434299"), alpha=0.3)
    for label in v.set_labels:
        if label is not None:
            label.set_fontweight("bold")
            label.set_fontsize(7)
    for label in v.subset_labels:
        if label is not None:
            label.set_fontweight("bold")
    ax.set_title("Gene overlap\n(CT8 vs CT20)", fontsize=8, fontweight="bold")

    fig.savefig(FIG_DIR / "FigureS7a_venn.svg", bbox_inches="tight")
    fig.savefig(FIG_DIR / "FigureS7a_venn.png", bbox_inches="tight", dpi=200)


if __name__ == "__main__":
    main()
