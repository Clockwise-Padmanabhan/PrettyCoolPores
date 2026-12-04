#!/bin/bash
# Downloads GSE133398 (SRP212166) paired-end reads, trims adapters (cutadapt) and quantifies transcripts with Salmon.
# USAGE: bash salmon_GSE133398.sh [path/to/salmon/index]

BASE_DIR=".."

SRP="SRP212166"
SALMON_INDEX="${BASE_DIR}/data/transcriptome_ext_index"
OUTDIR="${BASE_DIR}/results/GSE133398/salmon"
LOG="${OUTDIR}/${SRP}.log"
CORES=7

if [ ! -z "$1" ]; then
    SALMON_INDEX="$1"
fi

mkdir -p "${OUTDIR}"
echo "Run on $(date)" > "$LOG"
salmon --version >> "$LOG"
fasterq-dump --version >> "$LOG"
cutadapt --version >> "$LOG"

# GSE133398 runs: SRR9606468-71 = Cre (Srsf3-KO), SRR9606472-75 = GFP (control)
for line in SRR9606468 SRR9606469 SRR9606470 SRR9606471 SRR9606472 SRR9606473 SRR9606474 SRR9606475
do
    echo ""
    echo "======================================"
    echo "Processing sample: $line"
    echo "======================================"

    echo "[1/4] Prefetching $line..."
    prefetch -O "${BASE_DIR}/raw_data/" "$line" >> "$LOG"

    R1="${BASE_DIR}/temp/${line}_1.fastq.gz"
    R2="${BASE_DIR}/temp/${line}_2.fastq.gz"

    if [ ! -f "$R1" ] || [ ! -f "$R2" ]; then
        echo "[2/4] Converting .sra to paired .fastq.gz..."
        fasterq-dump --threads 6 \
            --split-files \
            --outdir "${BASE_DIR}/temp/" \
            "${BASE_DIR}/raw_data/${line}/${line}.sra" \
            >> "$LOG" 2>&1
        gzip "${BASE_DIR}/temp/${line}_1.fastq"
        gzip "${BASE_DIR}/temp/${line}_2.fastq"
    else
        echo "[2/4] FASTQ files already exist, skipping fasterq-dump."
    fi

    TRIMMED_R1="${BASE_DIR}/temp/${line}_trimmed_R1.fastq.gz"
    TRIMMED_R2="${BASE_DIR}/temp/${line}_trimmed_R2.fastq.gz"

    if [ ! -f "$TRIMMED_R1" ] || [ ! -f "$TRIMMED_R2" ]; then
        # HiSeq 2500, full-length mRNA -- adapter only, no polyG/polyA/T trim needed
        echo "[3/4] Trimming Illumina adapters with cutadapt (paired-end)..."
        cutadapt \
            -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
            -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
            --minimum-length 20 \
            -j "$CORES" \
            -o "$TRIMMED_R1" \
            -p "$TRIMMED_R2" \
            "$R1" "$R2" \
            >> "$LOG" 2>&1
    else
        echo "[3/4] Trimmed files already exist, skipping cutadapt."
    fi

    echo "[4/4] Running Salmon quantification (paired-end)..."
    SALMON_START=$(date +%s)
    salmon quant -i "$SALMON_INDEX" \
        -l A \
        -p "$CORES" \
        --seqBias --gcBias \
        -1 "$TRIMMED_R1" \
        -2 "$TRIMMED_R2" \
        -o "${OUTDIR}/${line}/" \
        1>> "$LOG"
    SALMON_END=$(date +%s)
    SALMON_ELAPSED=$(( (SALMON_END - SALMON_START) / 60 ))
    echo "Done with $line! Salmon took ${SALMON_ELAPSED} minutes."
    echo "Check lib_format_counts.json in ${OUTDIR}/${line}/ to verify ISR detection."
done

echo ""
echo "======================================"
echo "All samples processed successfully!"
echo "Results in: $OUTDIR"
echo "======================================"
