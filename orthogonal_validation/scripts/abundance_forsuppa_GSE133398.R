#!/usr/bin/env Rscript
# Filters and normalizes GSE133398 transcript counts into the SUPPA expression table (combined_norm.tab).

library(tximport)

SALMON_DIR  <- "../results/GSE133398/salmon"
OUTPUT_DIR  <- "../results/GSE133398"
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# WT = GFP control, KO = Cre (Srsf3-KO); order matches the split step of run_suppa_GSE133398.sh
sample_ids <- c(
  "SRR9606472", "SRR9606473", "SRR9606474", "SRR9606475",
  "SRR9606468", "SRR9606469", "SRR9606470", "SRR9606471"
)
sample_names <- c("WT_a", "WT_b", "WT_c", "WT_d",
                  "KO_a", "KO_b", "KO_c", "KO_d")

quant_files <- file.path(SALMON_DIR, sample_ids, "quant.sf")
names(quant_files) <- sample_names

missing <- quant_files[!file.exists(quant_files)]
if (length(missing) > 0) stop("Missing quant.sf files:\n", paste(missing, collapse="\n"))
cat("All 8 quant.sf files found.\n")

cat("Running tximport (transcript level)...\n")
txi_tx <- tximport(quant_files, type = "salmon", txOut = TRUE)
raw_counts_tx <- txi_tx$counts
cat("Transcripts imported:", nrow(raw_counts_tx), "\n")

cat("Filtering low-expressed transcripts...\n")
keep <- rowSums(raw_counts_tx > 5) >= 2
counts_filtered <- raw_counts_tx[keep, ]
cat("Transcripts after filtering:", nrow(counts_filtered),
    "(removed:", sum(!keep), ")\n")

cat("Normalizing to total reads per sample...\n")
total_reads <- colSums(counts_filtered)
counts_norm <- sweep(counts_filtered, 2, total_reads, FUN = "/")

counts_suppa <- counts_norm   # no batch information for this dataset

cat("Exporting SUPPA expression table...\n")
suppa_table <- as.data.frame(counts_suppa)
colnames(suppa_table) <- sample_names

write.table(suppa_table,
            file      = file.path(OUTPUT_DIR, "combined_norm.tab"),
            sep       = "\t",
            quote     = FALSE,
            col.names = TRUE,
            row.names = TRUE)
cat("Saved: combined_norm.tab\n")
