#$ -S /bin/bash
#$ -l s_vmem=32G
#$ -l mem_req=32G
#$ -t 1-2
#$ -pe def_slot 4
#$ -m bea
#$ -M bharath.ananthasubramaniam@hu-berlin.de
#$ -o "$HOME/work_lies/logs"
#$ -j yes

rawdata="$HOME/work_lies/raw_data"
tools="$HOME/work_lies/tools/bin"
flair="$HOME/work_lies/tools/flair/flair.py"
outdir="$HOME/work_lies/data/FLAIR_$(date +%Y-%m-%d)"
logfile="${outdir}/align_correct.log"

mkdir -p $outdir
echo "$(date '+DATE: %d/%m/%y%nTIME: %H:%M:%S')" > $logfile
echo "using" >> $logfile
echo "minimap2 $("$tools/minimap2" --version)" >> $logfile
echo $("$tools/samtools" --version|head -n 2) >> $logfile
python $flair  --version 2>> $logfile

for filename in "${rawdata}/batch_${SGE_TASK_ID}/"*.fq; do
  prefix="$(basename "$filename"| cut -d'_' -f1,2)"

  python $flair align \
         --nvrna \
         -v1.3 \
         -t 8 \
         -g "${rawdata}/Mus_musculus.GRCm38.dna.primary_assembly.fa"  \
         -r $filename \
         -o "${outdir}/${prefix}_flair.aligned" \
         -m $tools \
         --samtools "$tools/samtools" \
         -c "$rawdata/mm10.chrom.size" \  
    && python $flair correct \
         -t 8 \
         -c "${rawdata}/mm10.chrom.sizes" \
         -q "${outdir}/${prefix}_flair.aligned.bed" \
         -g "$rawdata/Mus_musculus.GRCm38.dna.primary_assembly.fa" \
         -f "$rawdata/Mus_musculus.GRCm38.98.chr.gtf" \
         -o "${outdir}/${prefix}_flair.corrected" \
    && rm  "${outdir}/${prefix}_flair.aligned.sam"
done
