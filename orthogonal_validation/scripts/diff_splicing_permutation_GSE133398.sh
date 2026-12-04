#!/bin/bash
# Label-permutation null for GSE133398 differential splicing (Fig. S14b): reruns diffSplice on the
# 18 balanced sample swaps (2 WT + 2 KO per group) with the same settings. First row = true labels.
# Uses the PSI, ioe and expression files from run_suppa_GSE133398.sh.
# USAGE: bash diff_splicing_permutation_GSE133398.sh

IN="../results/GSE133398/suppa"
NORM_TABLE="../results/GSE133398/combined_norm.tab"
OUTDIR="$(mktemp -d)"   # temporary diffSplice files (~750 MB), deleted at the end
SUMMARY="../results/GSE133398/permutation_null.tsv"
mkdir -p "${OUTDIR}"

# data columns: $1 = id, $2-$5 = WT_a-d, $6-$9 = KO_a-d
NAMES=(- id WT_a WT_b WT_c WT_d KO_a KO_b KO_c KO_d)   # NAMES[c] = name of data column c
EVENTS="A3 A5 AF AL MX RI SE"

# keep the id column + the listed data columns; header = sample names only
select_cols () {  # $1 = columns, $2 = input file, $3 = output file
    local header=""
    for c in $1; do header="${header}${header:+\t}${NAMES[$c]}"; done
    echo -e "${header}" > "$3"
    awk -v c="$1" 'BEGIN{OFS="\t"; n=split(c,k," ")} NR>1{line=$1; for(i=1;i<=n;i++) line=line OFS $k[i]; print line}' "$2" >> "$3"
}

echo -e "run\tgroup_A\tgroup_B\tn_tested_all\tn_sig_all\tn_tested_canonical\tn_sig_canonical" > "${SUMMARY}"

SPLITS=("2 3 4 5|6 7 8 9")   # true labels first
for wt in "2 3" "2 4" "2 5"; do
    for ko in "6 7" "6 8" "6 9" "7 8" "7 9" "8 9"; do
        A="$wt $ko"; B=""
        for c in 2 3 4 5 6 7 8 9; do [[ " $A " == *" $c "* ]] || B="$B $c"; done
        SPLITS+=("$A|${B# }")
    done
done

k=0
for s in "${SPLITS[@]}"; do
    A="${s%|*}"; B="${s#*|}"
    tag=$([ $k -eq 0 ] && echo true_labels || echo "perm_$((k-1))")
    d="${OUTDIR}/${tag}"; mkdir -p "$d"
    select_cols "$A" "${NORM_TABLE}" "$d/A.tpm"
    select_cols "$B" "${NORM_TABLE}" "$d/B.tpm"
    for e in $EVENTS; do
        select_cols "$A" "${IN}/${e}_strict.psi" "$d/${e}_A.psi"
        select_cols "$B" "${IN}/${e}_strict.psi" "$d/${e}_B.psi"
        suppa.py diffSplice --method empirical --input "${IN}/transcriptome_ext_${e}_strict.ioe" \
            --psi "$d/${e}_A.psi" "$d/${e}_B.psi" --tpm "$d/A.tpm" "$d/B.tpm" -gc \
            -o "$d/diff_${e}" > /dev/null   # SUPPA errors still show
    done
    # count tested (dPSI not nan) and significant (|dPSI| > 0.1 & p < 0.05) events
    count () { awk -F'\t' 'FNR>1 && $2!="nan"{t++; if(($2>0.1||$2<-0.1) && $3<0.05) s++} END{print t+0"\t"s+0}' "$@"; }
    files () { for e in "$@"; do f="$d/diff_${e}.dpsi"; [ -f "$f" ] || f="$f.temp.0"; echo "$f"; done; }
    all=$(count $(files A3 A5 AF AL MX RI SE))
    can=$(count $(files A3 A5 MX RI SE))   # canonical AS only (AF/AL excluded)
    gA=$(for c in $A; do printf "%s," "${NAMES[$c]}"; done); gB=$(for c in $B; do printf "%s," "${NAMES[$c]}"; done)
    echo -e "${tag}\t${gA%,}\t${gB%,}\t${all}\t${can}" | tee -a "${SUMMARY}"
    k=$((k+1))
done
rm -rf "${OUTDIR}"
echo "Saved: ${SUMMARY}"
