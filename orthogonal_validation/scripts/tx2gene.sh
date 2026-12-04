#!/bin/bash
# Transcript to gene table from the GTF (transcript, gene, gene name, chr, start, end, strand), used by the R scripts.
# USAGE: bash tx2gene.sh

GTF="../data/transcriptome_productivity.gtf"
OUT="../data/tx2gene_transcriptome_productivity.tsv"

awk -F'\t' 'function attr(key,   m) { if (match($9, key " \"[^\"]*\"")) { m = substr($9, RSTART, RLENGTH); sub(key " \"", "", m); sub("\"$", "", m); return m } return "" }
$3 == "transcript" { print attr("transcript_id") "\t" attr("gene_id") "\t" attr("gene_name") "\t" $1 "\t" $4 "\t" $5 "\t" $7 }' "$GTF" > "$OUT"
echo "Saved: $OUT ($(wc -l < "$OUT") transcripts)"
