#!/usr/bin/env Rscript
# Gene-level DESeq2 on GSE133398, Srsf3-KO vs control, with apeglm-shrunken log2 fold changes (Fig. S14a).

library(tximport)
library(DESeq2)
library(apeglm)

SALMON_DIR  <- "../results/GSE133398/salmon"
TX2GENE     <- "../data/tx2gene_transcriptome_productivity.tsv"
OUTPUT_DIR  <- "../results/GSE133398"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# WT = GFP control, KO = Cre (Srsf3-KO)
sample_ids <- c(
  "SRR9606472", "SRR9606473", "SRR9606474", "SRR9606475",
  "SRR9606468", "SRR9606469", "SRR9606470", "SRR9606471"
)
sample_names <- c("WT_a", "WT_b", "WT_c", "WT_d",
                  "KO_a", "KO_b", "KO_c", "KO_d")
conditions   <- c("WT", "WT", "WT", "WT", "KO", "KO", "KO", "KO")

col_data <- data.frame(
  sample    = sample_names,
  condition = factor(conditions, levels = c("WT", "KO")),
  row.names = sample_names
)

quant_files <- file.path(SALMON_DIR, sample_ids, "quant.sf")
names(quant_files) <- sample_names

missing <- quant_files[!file.exists(quant_files)]
if (length(missing) > 0) stop("Missing quant.sf files:\n", paste(missing, collapse="\n"))
cat("All 8 quant.sf files found.\n")

cat("Reading tx2gene...\n")
t2g <- read.delim(TX2GENE, header = FALSE,
                  col.names = c("tx_id", "gene_id", "gene_name", "chr", "start", "end", "strand"))
tx2gene <- t2g[, c("tx_id", "gene_id")]
gene_names <- unique(t2g[, c("gene_id", "gene_name")])
cat("tx2gene built:", nrow(tx2gene), "transcripts.\n")

cat("\nRunning DESeq2 (gene-level)...\n")

txi_gene <- tximport(quant_files,
                     type    = "salmon",
                     tx2gene = tx2gene,
                     txOut   = FALSE)

dds <- DESeqDataSetFromTximport(txi_gene,
                                colData = col_data,
                                design  = ~ condition)
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "KO", "WT"))
res_shrunk <- lfcShrink(dds, coef = "condition_KO_vs_WT", type = "apeglm")

res_df <- as.data.frame(res)
res_df$log2FoldChange_raw <- res_df$log2FoldChange
res_df$log2FoldChange     <- res_shrunk$log2FoldChange   # shrunken, used for plots and thresholds
res_df$gene_name <- gene_names$gene_name[match(rownames(res_df), gene_names$gene_id)]
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]

write.table(res_df,
            file      = file.path(OUTPUT_DIR, "deseq2_GSE133398.tsv"),
            sep       = "\t",
            quote     = FALSE,
            col.names = NA)

sig <- sum(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.5, na.rm = TRUE)
cat("DESeq2 significant genes (|log2FC|>0.5, padj<0.05):", sig, "\n")
cat("Saved: deseq2_GSE133398.tsv\n")

cat("\n=== DONE ===\n")
cat("WT = GFP control (SRR9606472-75), KO = Cre / Srsf3-KO (SRR9606468-71)\n")
