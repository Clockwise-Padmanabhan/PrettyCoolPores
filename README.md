# Circadian PERIOD complexes regulate chromatin residence of splicing factors to shape transcript diversity

Code for reproducible bioinformatics analysis and figures in the manuscript.

**Preprint** (bioRxiv): https://www.biorxiv.org/content/10.1101/2024.12.23.630108v1

## Repository structure
| Folder | Contents |
|--------|-----------|
| prettycoolpores_new-main/	| Main analysis of Nanopore long-read data from wild-type and Per knockout samples: transcriptome generation (FLAIR), quantification (Salmon), alternative splicing analysis (SUPPA) and figures
| orthogonal_validation/ | Gene-level rhythmicity, the WT CT8 vs CT20 comparison and the reanalysis of Srsf3-KO hepatocytes, GSE133398

Each folder has its own README with the script order, inputs and requirements.

### Where to start
Start with prettycoolpores_new-main to build or download the transcriptome and run the main splicing analysis.
Then go to orthogonal_validation. It uses the transcriptome, quantification and productivity files from the main analysis.

### Data
Nanopore raw reads and Salmon quantification: GEO GSE284114
Transcriptome (GTF) and PSI tables: [Zenodo](https://doi.org/10.5281/zenodo.25231932)
Srsf3-KO and control hepatocytes: GEO GSE133398

Reference genome: mouse GRCm39 (mm39).
