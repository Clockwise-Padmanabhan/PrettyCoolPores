## Orthogonal Validation  
This folder includes code used for the gene-level rhythmicity analysis, the CT8 vs CT20 comparison and the Srsf3-KO reanalysis (Fig. 1b, 1c, 1g, S1i, S7a, S14) for project:  
    **"Circadian PERIOD complexes regulate chromatin residence of splicing factors to shape transcript diversity"**

**Inputs** (in `data/`)
* `transcriptome_productivity.gtf`: Ensembl GRCm39 release 108 + FLAIR novel isoforms (`prodc.sh` in `prettycoolpores_new-main`), provided with the paper
* `salmon_2024-09-25/`: Nanopore Salmon quantification (.sf), GEO GSE284114
* `productivity.txt`: transcript productivity (FLAIR predictProductivity, `prodc.sh`)
* `rhythmic_AS_events.xlsx`: rhythmic AS events (supplementary table of the paper)
* GSE133398 (Srsf3-KO vs control hepatocytes): SRA SRP212166, downloaded by `salmon_GSE133398.sh`. Salmon index: GTF transcripts (gffread) with the GRCm39 genome as decoy, `salmon index -k 31 --keepDuplicates`

**0. Transcript to gene table**  
script: `tx2gene.sh`

**1. Srsf3-KO hepatocytes, GSE133398 (Fig. S14)**  
Tools used: Salmon, cutadapt, SUPPA (https://github.com/comprna/SUPPA)  
scripts, in order:
* `salmon_GSE133398.sh`: download, trimming and quantification
* `abundance_forsuppa_GSE133398.R`: expression table for SUPPA
* `run_suppa_GSE133398.sh`: events, PSI and diffSplice
* `deseq2_GSE133398.R`: gene-level DESeq2, shrunken log2FC (apeglm)
* `diff_splicing_permutation_GSE133398.sh`: label-permutation null
* `FigureS14_2026_12_03.py`: **Fig. S14a, S14b**

dPSI from SUPPA = mean(KO) - mean(control), although the dpsi header reads "WT-KO".

**2. Gene-level rhythmicity (Fig. 1b, S1i, 1c, 1g)**  
scripts:
* `Figure1b_S1i_2026_12_03.R`: **Fig. 1b, S1i**
* `tx_rhythmicity.R`: transcript-level rhythmicity (source data)
* `Figure1c_2026_12_03.R`: **Fig. 1c**
* `Figure1g_2026_12_03.py`: **Fig. 1g**

**3. WT CT8 vs CT20 (Fig. S7a)**  
scripts:
* `diff_splicing_ct8_ct20.sh`: SUPPA, dPSI = CT20 - CT8
* `deseq2_ct8_ct20.R`: transcript-level DESeq2
* `FigureS7a_2026_12_03.py`: **Fig. S7a**

**4. Source data**  
script: `source_data_2026_12_03.py` (run last)

**Software**
* Salmon 2.2.1, sra-tools 3.4.1, cutadapt 5.2, gffread, SUPPA 2.3 (`suppa.py` on the PATH)
* R 4.4.2: tximport 1.34.0, DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.2, dplyr 1.2.0, tidyr 1.3.2, stringr 1.6.0, tibble 3.3.1, ggplot2 4.0.2, ggthemes 5.2.0, ggnewscale 0.5.2, patchwork 1.3.2, svglite 2.2.2
* Python 3.10: pandas 2.3.3, numpy 1.26.4, scipy 1.15.2, statsmodels 0.13.5, scikit-learn 1.7.2, matplotlib 3.10.9, matplotlib-venn 1.1.2, adjustText 1.4.0, openpyxl 3.1.5

**Note**: Scripts to be run from the scripts folder, as they follow relative paths (`../data`, `../results`, `../figures`).
