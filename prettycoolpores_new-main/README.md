
## PrettyCoolPores
This repository includes code used for bioinformatics analysis and figures for project :
    **"Circadian PERIOD proteins sculpt the mammalian alternative splicing landscape"**  
    Bioarchive link: https://www.biorxiv.org/content/10.1101/2024.12.23.630108v1 

**PrettyCoolPores**    
The following scripts use the result obtained from flair transcriptome generation and salmon quantification, (earlier scripts: https://box.hu-berlin.de/d/1075d20d42334f5e916c/?p=%2Fscripts&mode=list). Alignment done on mm39 mouse genome. Result folders used as input are: FLAIR: FLAIR_2024-09-11, salmon: salmon_2024-09-25. 
# Circadian PERIOD proteins sculpt the mammalian alternative splicing landscape

Code for the bioinformatics analysis and figures of the project "Circadian PERIOD proteins sculpt the mammalian alternative splicing landscape".
bioRxiv: https://www.biorxiv.org/content/10.1101/2024.12.23.630108v1 

## Overview

```
GEO reads -> 1. align + correct -> 2. collapse -> 3. quantify
          -> 4. abundance -> 5. SUPPA events + PSI -> 6. differential splicing
          -> 7. figures (and 8. productivity)
```

Steps 1-3 build the transcriptome and quantify it (FLAIR + Salmon). Steps 4-8 are the downstream analysis. Alignment was done on the mm39 mouse genome. Result folders used as input: FLAIR `FLAIR_2024-09-11`, Salmon `salmon_2024-09-25`.

General notes: run scripts from the script folder, since most use relative paths. Update `path/for/suppa` and `path/for/FLAIR` to your own run. All R packages are loaded within the scripts.

## Data

- Raw reads and Salmon quantification files: GEO dataset: GSE284114 
- Transcriptome (GTF) and PSI tables:

## Part A. Transcriptome generation and quantification

SGE cluster scripts (the `#$` lines are SGE directives). Edit the paths at the top of each script and run in order.

**Requirements:** FLAIR, minimap2, samtools, bedtools, Salmon, gffread. Reference files in `raw_data/`: genome FASTA, Ensembl GTF, chromosome sizes.

**Raw reads.** Arrange the reads from GEO as one FASTQ per sample in `raw_data/batch_1/` and `raw_data/batch_2/`. The sample name is the first two `_`-separated fields of the file name (`CT<time>_<rep>_...fq` for WT, `KO<time>_<rep>_...fq` for Per KO). `[copy_raw_data.sh]` shows how we collected the files on our cluster (internal paths, for documentation only).

**Raw reads.** Arrange the reads from GEO as one FASTQ per sample in `raw_data/batch_1/` and `raw_data/batch_2/`. The sample name is the first two `_`-separated fields of the file name (`CT<time>_<rep>_...fq` for WT, `KO<time>_<rep>_...fq` for Per KO). `[copy_raw_data.sh]` shows how we collected the files on our cluster (internal paths, for documentation only).

### 1. Align and correct: `[align_correct.sh]`
Aligns each sample to the genome (`flair align --nvrna`) and corrects splice junctions with the reference annotation (`flair correct`). Array job, one task per batch.
Output: `<sample>_flair.corrected.bed/.psl`.

### 2. Build the extended transcriptome: `[collapse.sh]`
Combines the corrected junctions of all samples and collapses the reads into isoforms (`flair collapse`, `--support 20 --filter nosubset --stringent`). Novel isoforms are added to the Ensembl GTF with `gffread`.
Output: `transcriptome_ext.gtf`, `transcriptome_ext.fa`.

### 3. Quantify: `[quantify.sh]`
Maps each sample's reads to the extended transcriptome (minimap2 `-ax map-ont -p 0.99 -N 100`) and quantifies with Salmon (`--ont -l A`). Array job, one task per batch.
Output: `quant_<sample>/quant_<sample>.sf` (also in GEO).

## Part B. Splicing analysis and figures

**1. Abundance of expressed transcripts per sample**  
Script: `abundance for suppa.R`
Needs the transcriptome `.gtf` and the Salmon `.sf` files. Generates the three abundance (no batch effect, no log) files used to run SUPPA and differential SUPPA.

### 5. Alternative splicing events and PSI per sample
Tool: [SUPPA](https://github.com/comprna/SUPPA). Script: `run_suppa.sh`
Takes the transcriptome and the abundance per transcript, generates the alternative splicing events (`.ioe` files) and their PSI values per sample (`.psi` files).

### 6. Differential splicing (KO vs WT, CT20)
Tool: [SUPPA](https://github.com/comprna/SUPPA). Script: `diff_suppa.sh`
Takes the expression, makes the `.ioe` files and calculates PSI. **ΔPSI = KO − WT**, so a positive ΔPSI means higher inclusion in KO. dPSI is saved as `.dpsi.temp`. This is not an issue (it relates to relative/absolute paths in SUPPA, see the SUPPA issues page).

### 7. Downstream analysis and figure generation
Scripts: `Figure1_2026_12_14.R`, `Figure2_2026_12_14.R`, `Figure3_2026_12_14.R`, `fig4_1_2026_12_14`, `fig4_2_2026_12_14`, `Figure5_2026_12_14`


### 8. Productivity per transcript
Tool: FLAIR predict productivity command (https://flair.readthedocs.io/en/latest/). Script: `prodc.sh`
Makes an extended GTF, converts it to BED12 and runs FLAIR's productivity prediction. Needs FLAIR, `gtftogenepred` and `genepredtobed`, installed or in an environment. Installing all three together in one environment was problematic, so the commands can be run separately to get the same results.

### [R1] Transcript structure plots for selected genes
script: revision_plots_structureZoom.R
Plots the exon structure of selected transcripts of a gene from the transcriptome GTF.

Input: `results/FLAIR_2024-09-11/transcriptome_productivity.sorted.gtf`.

The plots are made with the function `plot_gene_transcripts()`, which is called once per gene at the end of the script. It takes the gene name, the transcript IDs (`tx_all`), the strand and the coordinates of a region to highlight (`start`/`end`, and optionally `start2`/`end2`).
Output in `Manuscript_figures_revision<date>/`:
* `<GeneName>_gene.png`: exons, CDS and introns of the selected transcripts, with the highlighted region in purple
* `<GeneName>_gene_zoom.png`: the same plot zoomed on the first exons, with the distance between the transcripts in nt

 ### [R2] Phase and amplitude variation between transcripts of a gene
script: revision_standardSD.R
Compares the circadian phase and amplitude of the transcripts of the same gene.

Input: `results/lists/circadian_analysis.txt` (table of the circadian analysis of transcripts).

* Keeps genes with at least one rhythmic transcript (gene FDR < 0.05) and counts, per gene, the number of transcripts, the number of rhythmic transcripts (transcript FDR < 0.05) and whether all of them are rhythmic.
* Calculates the standard deviation of the phase (linear and circular) and of the amplitude across the transcripts of each gene.
* For genes with more than one transcript, plots the number of genes with all transcripts rhythmic vs not all, and histograms of the phase and amplitude standard deviations for each group.

Output: `circ_plot*.svg` figures in `Manuscript_figures_revision<date>/`. 

**Note**: Scripts to be run from the script folder as most follow relative paths for loading files 
