## orthogonal_validation
This folder includes code used for the gene-level rhythmicity analysis, the CT8 vs CT20 comparison and the Srsf3-KO reanalysis for project:
    **"Circadian PERIOD complexes regulate chromatin residence of splicing factors to shape transcript diversity"**

Figures: Fig. 1b, 1c, 1g, S1i, S7a, S14a, S14b.

**Note**: Scripts are run from the scripts folder, as they follow relative paths. Inputs go in `data/`; the scripts write tables to `results/` and figures to `figures/`.

**Inputs**
* `data/transcriptome_productivity.gtf`: transcriptome of the main analysis (Ensembl GRCm39 release 108 annotation + FLAIR novel isoforms, made with `prodc.sh` in `prettycoolpores_new-main`); provided with the paper
* `data/salmon_2024-09-25/`: Nanopore Salmon quantification of the WT and PerKO liver time series, one folder per sample (`quant_CT0_1/quant_CT0_1.sf`, ...); GEO GSE284114
* `data/productivity.txt`: predicted transcript productivity (FLAIR predictProductivity, `prodc.sh` in `prettycoolpores_new-main`)
* `data/rhythmic_AS_events.xlsx`: rhythmic AS events (supplementary table of the paper)
* GSE133398, Srsf3-KO (Cre) and control (GFP) hepatocytes, 4 + 4 paired-end samples: SRA SRP212166 (SRR9606468 to SRR9606475), downloaded by `salmon_GSE133398.sh`
* Genome for the Salmon index: Ensembl GRCm39 release 108, `Mus_musculus.GRCm39.dna.primary_assembly.fa`

Salmon index with genome decoys (once, from `data/`):
```bash
gffread -w transcriptome.fa -g Mus_musculus.GRCm39.dna.primary_assembly.fa transcriptome_productivity.gtf
grep "^>" Mus_musculus.GRCm39.dna.primary_assembly.fa | cut -d " " -f 1 | sed 's/>//' > decoys.txt
cat transcriptome.fa Mus_musculus.GRCm39.dna.primary_assembly.fa > gentrome.fa
salmon index -t gentrome.fa -i transcriptome_ext_index --decoys decoys.txt -k 31 --keepDuplicates
```

**Run order** (from `scripts/`)

0. `tx2gene.sh`: transcript to gene table from the GTF (`data/tx2gene_transcriptome_productivity.tsv`), used by the R scripts

**1. Srsf3-KO hepatocytes, GSE133398 (Fig. S14)**
1. `salmon_GSE133398.sh`: downloads the reads, trims adapters (cutadapt), quantifies with Salmon (`results/GSE133398/salmon/`)
2. `abundance_forsuppa_GSE133398.R`: filtered, normalized expression table for SUPPA (`combined_norm.tab`)
3. `run_suppa_GSE133398.sh`: SUPPA events, PSI per sample and diffSplice, Srsf3-KO vs control (`results/GSE133398/suppa/`)
4. `deseq2_GSE133398.R`: gene-level DESeq2 with apeglm-shrunken log2FC
5. `diff_splicing_permutation_GSE133398.sh`: label-permutation null for the number of significant events (18 balanced swaps)
6. `FigureS14_2026_12_03.py`: **Fig. S14a, S14b**

dPSI from SUPPA diffSplice = mean(KO) - mean(control), although the column header of the dpsi file reads "WT-KO".

**2. Gene-level rhythmicity (Fig. 1b, S1i, 1c, 1g)**
7. `Figure1b_S1i_2026_12_03.R`: gene-level rhythmicity (DESeq2 LRT, cosinor) and gene/isoform z-score heatmaps: **Fig. 1b, S1i**
8. `tx_rhythmicity.R`: transcript-level rhythmicity (isoform columns of the source data)
9. `Figure1c_2026_12_03.R`: gene and isoform time courses, expressed isoforms only (> 5 reads in >= 2 samples); Arntl shown as Bmal1: **Fig. 1c**
10. `Figure1g_2026_12_03.py`: rhythmic genes vs genes with rhythmic AS events: **Fig. 1g**

**3. WT CT8 vs CT20 (Fig. S7a)**
11. `diff_splicing_ct8_ct20.sh`: SUPPA events, PSI and diffSplice, CT8 vs CT20 (dPSI = CT20 - CT8)
12. `deseq2_ct8_ct20.R`: transcript-level DESeq2, CT20 vs CT8
13. `FigureS7a_2026_12_03.py`: differentially expressed vs differentially spliced genes: **Fig. S7a**

**4. Source data**
14. `source_data_2026_12_03.py`: `results/Source_data_orthogonal_validation.xlsx`, one sheet per panel

**Software and versions**
* Salmon 2.2.1, sra-tools 3.4.1 (prefetch, fasterq-dump), cutadapt 5.2, gffread, SUPPA 2.3 (https://github.com/comprna/SUPPA)
* R 4.4.2: tximport 1.34.0, DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.2, dplyr 1.2.0, tidyr 1.3.2, stringr 1.6.0, tibble 3.3.1, ggplot2 4.0.2, ggthemes 5.2.0, ggnewscale 0.5.2, patchwork 1.3.2, svglite 2.2.2
* Python 3.10: pandas 2.3.3, numpy 1.26.4, scipy 1.15.2, statsmodels 0.13.5, scikit-learn 1.7.2, matplotlib 3.10.9, matplotlib-venn 1.1.2, adjustText 1.4.0, openpyxl 3.1.5

**Installation**

Python environment and SUPPA 2.3 (the scripts call `suppa.py`, which must be on the PATH):
```bash
conda create -n suppa_env python=3.10
conda activate suppa_env
pip install numpy pandas scipy scikit-learn "statsmodels==0.13.5" matplotlib matplotlib-venn adjustText openpyxl
git clone --branch v2.3 https://github.com/comprna/SUPPA.git
printf '#!/bin/bash\nexec python "%s" "$@"\n' "$PWD/SUPPA/suppa.py" > "$CONDA_PREFIX/bin/suppa.py"
chmod +x "$CONDA_PREFIX/bin/suppa.py"
```

R packages:
```r
install.packages(c("BiocManager", "bbmle", "dplyr", "tidyr", "stringr", "tibble",
                   "ggplot2", "ggthemes", "ggnewscale", "patchwork", "svglite"))
BiocManager::install(c("tximport", "DESeq2", "apeglm", "limma"))
```
