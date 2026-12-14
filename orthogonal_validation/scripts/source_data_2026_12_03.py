#!/usr/bin/env python3
"""
Source data workbook for Fig. 1b, 1c, 1g, S1i, S7a and S14 (README sheet + one sheet per panel).
Collects the result tables written by the other scripts; run them first.
"""
import os
import pandas as pd

RES = "../results"
RHY = os.path.join(RES, "rhythmicity")
OUT = os.path.join(RES, "Source_data_orthogonal_validation.xlsx")

sheets, readme = {}, []


def add(name, df, panel, content, source):
    sheets[name] = df
    readme.append([name, panel, content, len(df), source])


# Fig. 1b / S1i: gene- and isoform-level rhythmicity results (773 genes)
g = pd.read_csv(os.path.join(RHY, "gene_rhythmicity_significant.csv"))
add("Fig1b_genes", g, "Fig. 1b, S1i (left)", "Rhythmic genes: DESeq2 LRT cosinor, padj < 0.05; phase (h), amplitude",
    "results/rhythmicity/gene_rhythmicity_significant.csv")
t = pd.read_csv(os.path.join(RHY, "tx_rhythmicity_results.csv"))
t = t[t.gene_id.isin(g.gene_id)]   # heatmap shows all expressed isoforms of the rhythmic genes
add("Fig1b_isoforms", t, "Fig. 1b, S1i (right)", f"All expressed isoforms of the rhythmic genes ({(t.padj < 0.05).sum()} rhythmic, padj < 0.05)",
    "results/rhythmicity/tx_rhythmicity_results.csv, rhythmic genes only")

# Fig. 1g: rhythmic genes vs genes with rhythmic AS events
as_tab = pd.read_excel("../data/rhythmic_AS_events.xlsx")
rhy, asg = set(g.gene_id), set(as_tab["geneID"].dropna())
names = dict(zip(g.gene_id, g.gene_name))
if "geneName" in as_tab.columns:
    names.update(dict(zip(as_tab["geneID"], as_tab["geneName"])))
rows = [(x, names.get(x), "rhythmic genes only") for x in sorted(rhy - asg)] + \
       [(x, names.get(x), "both") for x in sorted(rhy & asg)] + \
       [(x, names.get(x), "rhythmic AS only") for x in sorted(asg - rhy)]
venn = pd.DataFrame(rows, columns=["gene_id", "gene_name", "set"])
add("Fig1g", venn, "Fig. 1g", "Gene sets of the Venn: " + ", ".join(f"{k} = {v}" for k, v in venn.set.value_counts().items()),
    "gene_rhythmicity_significant.csv + data/rhythmic_AS_events.xlsx")

# Fig. S7a: CT8 vs CT20, DE transcripts and DS events (canonical AS only), from FigureS7a_2026_12_03.py
de = pd.read_csv(os.path.join(RES, "ct8_vs_ct20", "FigureS7a_DE_transcripts.csv")).rename(columns={"log2FoldChange": "log2FC (CT20 / CT8)"})
ds = pd.read_csv(os.path.join(RES, "ct8_vs_ct20", "FigureS7a_DS_events.csv")).rename(columns={"dpsi": "dPSI (CT20 - CT8)"})
add("FigS7a_DE", de, "Fig. S7a", f"DE transcripts CT8 vs CT20 (padj < 0.05, |log2FC| > 1.5): {de.gene_id.nunique()} genes",
    "results/ct8_vs_ct20/FigureS7a_DE_transcripts.csv")
add("FigS7a_DS", ds, "Fig. S7a", f"DS events CT8 vs CT20, canonical AS (|dPSI| > 0.1, p < 0.05): {ds.gene_id.nunique()} genes",
    "results/ct8_vs_ct20/FigureS7a_DS_events.csv")

# Fig. S14a, S14b
s14a = pd.read_csv(os.path.join(RES, "GSE133398", "deseq2_GSE133398.tsv"), sep="\t", index_col=0)
s14a = s14a.rename_axis("gene_id").reset_index().dropna(subset=["padj"])   # genes tested and plotted
add("FigS14a", s14a, "Fig. S14a", "DESeq2 gene level, Srsf3-KO vs control; log2FoldChange = apeglm shrunken",
    "results/GSE133398/deseq2_GSE133398.tsv")
s14b = pd.read_csv(os.path.join(RES, "GSE133398", "FigureS14b_splicing_events.tsv"), sep="\t")
s14b = s14b.drop(columns=["neg_log10_p"]).rename(columns={"dPSI": "dPSI (KO - control)"})
add("FigS14b", s14b, "Fig. S14b", f"SUPPA events tested; sig = |dPSI| > 0.1 and p < 0.05 (n = {int(s14b.sig.sum())})",
    "results/GSE133398/FigureS14b_splicing_events.tsv")
perm = pd.read_csv(os.path.join(RES, "GSE133398", "permutation_null.tsv"), sep="\t")
add("FigS14b_permutations", perm, "Fig. S14b", "Significant events with true and permuted sample labels",
    "results/GSE133398/permutation_null.tsv")

# Fig. 1b / S1i heatmap values and Fig. 1c time courses (from Figure1b_S1i_2026_12_03.R, Figure1c_2026_12_03.R)
OD = RHY
add("Fig1b_S1i_gene_zscores", pd.read_csv(os.path.join(OD, "Fig1b_S1i_gene_zscores.csv")), "Fig. 1b, S1i (left)",
    "Heatmap values: per-gene z-score of VST, batch-corrected expression; rep 1 = Fig. 1b, rep 2 = S1i", "results/rhythmicity/Fig1b_S1i_gene_zscores.csv")
add("Fig1b_S1i_isoform_zscores", pd.read_csv(os.path.join(OD, "Fig1b_S1i_isoform_zscores.csv")), "Fig. 1b, S1i (right)",
    "Heatmap values: per-isoform z-score, as above", "results/rhythmicity/Fig1b_S1i_isoform_zscores.csv")
add("Fig1c_genes", pd.read_csv(os.path.join(OD, "Fig1c_gene_values.csv")), "Fig. 1c (blue)",
    "Gene aggregate: VST, batch-corrected expression per sample", "results/rhythmicity/Fig1c_gene_values.csv")
add("Fig1c_isoforms", pd.read_csv(os.path.join(OD, "Fig1c_isoform_values.csv")), "Fig. 1c (black, orange)",
    "Isoforms: VST, batch-corrected expression per sample", "results/rhythmicity/Fig1c_isoform_values.csv")

with pd.ExcelWriter(OUT) as xl:
    pd.DataFrame(readme, columns=["sheet", "panel", "content", "rows", "source"]).to_excel(xl, sheet_name="README", index=False)
    for name, df in sheets.items():
        df.to_excel(xl, sheet_name=name, index=False)
print("Saved:", OUT)
for r in readme:
    print(f"  {r[0]:22s} {r[3]!s:>6}  {r[2]}")
