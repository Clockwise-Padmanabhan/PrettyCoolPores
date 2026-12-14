#!/bin/bash
# This script takes the aligned and corrected reads from FLAIR to collapse the
# read to construct the denovo transcriptome.

#$ -S /bin/bash
#$ -l s_vmem=30G
#$ -l mem_req=30G
#$ -pe def_slot 6
#$ -m be
#$ -M bharath.ananthasubramaniam@hu-berlin.de
#$ -o "$HOME/work_lies/logs"
#$ -j y
#$ -r no

basedir="$HOME/work_lies"
rawdata="$basedir/raw_data"
tools="$basedir/tools/bin"
flair="$basedir/tools/flair/flair.py"
salmon="$tools/salmon"
outdir="$basedir/data/FLAIR_2022-01-05"
logfile="${outdir}/collapse.log"
txomefile="${outdir}/transcriptome_ext"

echo "$(date '+DATE: %d/%m/%y%nTIME: %H:%M:%S')" > $logfile
echo "using" >> $logfile
#echo $($salmon --version) >> $logfile
echo "minimap2 $("$tools/minimap2" --version)" >> $logfile
echo $("$tools/samtools" --version| head -n 2) >> $logfile
python $flair --version 2>> $logfile

fqfiles=""
for i in 1 2; do
  for filename in "${rawdata}/batch_${i}/"*.fq; do
    fqfiles+="${filename},"
  done
done

fqfiles="${fqfiles::-1}"

cat "${outdir}/"*_corrected.psl > "${outdir}/combined_juncs.psl"
status=$?
echo "PSL files were combined with exit status $status" >> $logfile

suffix="$(basename "$outdir"| cut -d'_' -f2)"
echo "The output files will have the prefix collapse_$suffix" >> $logfile

python $flair collapse \
       -g "${rawdata}/Mus_musculus.GRCm38.dna.primary_assembly.fa" \
       -r "$fqfiles" \
       -q "${outdir}/combined_juncs.psl" \
       -o "${outdir}/collapse_${suffix}" \
       -f "${rawdata}/Mus_musculus.GRCm38.98.chr.gtf" \
       -m $tools \
       --samtools "${tools}/samtools" \
       --bedtools "${tools}/bedtools" \
       --temp_dir "${basedir}/tmp" \
       --support 20 \
       --quality 0 \
       --filter nosubset \
       --stringent \
       --threads 6 \
       --mm2_arg=-2,-K1G \
       --split

status=$?
echo "Flair collapse ended with exit status $status" >> $logfile

# make an extended transcriptome fasta file
grep -F ">" "${outdir}/collapse_${suffix}.isoforms.fa" \
       	| sed -E -e 's/_.*$//' -e 's/(\-[0-9])*$//' \
	| cut -c2- \
	| sort \
	| uniq -u \
	| grep -v -E "^ENSMUST" > "${outdir}/novel_fasta_tx_list.txt"
status=$?
echo "List of new isoforms created with  exit status $status" >> $logfile

grep -F -f "${outdir}/novel_fasta_tx_list.txt" "${outdir}/collapse_${suffix}.isoforms.gtf" \
	| cat "${rawdata}/Mus_musculus.GRCm38.98.chr.gtf" - \
	| gffread -T --keep-genes -E - -o "${outdir}/transcriptome_ext.gtf"

gffread -w "${txomefile}.fa" \
	-g "${rawdata}/Mus_musculus.GRCm38.dna.primary_assembly.fa" \
	"${txomefile}.gtf"
status=$?
echo "Created extended transcriptome fasta  with exit status $status" >> $logfile

rm "${outdir}/novel_fasta_tx_list.txt"
