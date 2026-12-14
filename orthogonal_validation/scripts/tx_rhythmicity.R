#!/usr/bin/env Rscript
# Transcript-level rhythmicity in WT liver (DESeq2 LRT, cosinor); isoform columns of the Fig. 1b source data.

library(tximport)
library(DESeq2)
library(stringr)
library(dplyr)
library(tibble)

salmon_path <- "../data/salmon_2024-09-25/"
tx2gene_path <- "../data/tx2gene_transcriptome_productivity.tsv"
out_dir <- "../results/rhythmicity/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

count_threshold <- 5
min_samples <- 2
fdr_cutoff <- 0.05

t2g <- read.delim(tx2gene_path, header = FALSE,
                  col.names = c("transcript_id", "gene_id", "gene_name", "chr", "start", "end", "strand"))
tx2gene <- t2g %>% dplyr::select(transcript_id, gene_id) %>% distinct()
gene2name <- t2g %>% dplyr::select(gene_id, gene_name) %>%
  filter(!is.na(gene_name), gene_name != "") %>% distinct(gene_id, .keep_all = TRUE)

files <- list.files(path = salmon_path, pattern = "\\.sf$", full.names = TRUE, recursive = TRUE)
names(files) <- str_extract(files, "([CKTO]+\\d+_\\d)(?=\\.sf$)")
wt_files <- files[grepl("^CT", names(files))]

exp_design <- data.frame(sample_id = names(wt_files),
                         batch = factor(str_extract(names(wt_files), "(?<=_)\\d")),
                         time = as.numeric(str_extract(names(wt_files), "\\d+"))) %>%
  mutate(inphase = cos(2*pi*time/24), outphase = sin(2*pi*time/24))
rownames(exp_design) <- exp_design$sample_id

##---------------Transcript-level rhythmicity, whole WT transcriptome---------##
txi_tx_wt <- tximport(wt_files, type = "salmon", txOut = TRUE,
                       countsFromAbundance = "no", ignoreTxVersion = TRUE, dropInfReps = TRUE,
                       importer = function(x) read.delim(x))
counts_tx_wt <- txi_tx_wt$counts
mode(counts_tx_wt) <- "integer"
expressed_tx <- rownames(counts_tx_wt)[rowSums(counts_tx_wt > count_threshold) >= min_samples]
length(expressed_tx)

dds_tx <- DESeqDataSetFromTximport(txi_tx_wt, colData = exp_design, design = ~ batch + inphase + outphase)
dds_tx <- dds_tx[rownames(dds_tx) %in% expressed_tx, ]
dds_tx <- DESeq(dds_tx, reduced = ~batch, test = "LRT", fitType = "local")

res_tx <- DESeq2::results(dds_tx, independentFiltering = TRUE, alpha = fdr_cutoff, tidy = TRUE)

tx_results <- res_tx %>%
  dplyr::rename(transcript_id = row) %>%
  left_join(tx2gene, by = "transcript_id") %>%
  left_join(gene2name, by = "gene_id") %>%
  cbind(coef(dds_tx)[, c("inphase", "outphase")]) %>%
  mutate(phase = 12/pi * (atan2(outphase, inphase) %% (2*pi)),
         amp = sqrt(inphase^2 + outphase^2)) %>%
  relocate(transcript_id, gene_id, gene_name)
write.csv(tx_results, paste(out_dir, "tx_rhythmicity_results.csv", sep=""), row.names = FALSE)

tx_valid <- tx_results %>% filter(!is.na(padj))
sig_tx <- tx_valid %>% filter(padj < fdr_cutoff)
write.csv(sig_tx, paste(out_dir, "tx_rhythmicity_significant.csv", sep=""), row.names = FALSE)

nrow(sig_tx)
100 * nrow(sig_tx) / nrow(tx_valid)
