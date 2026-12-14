#$ -S /bin/bash
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -t 1-2
#$ -pe def_slot 8
#$ -m be
#$ -M bharath.ananthasubramaniam@hu-berlin.de
#$ -o "$HOME/work_lies/logs"
#$ -j yes

basedir="$HOME/work_lies"
rawdata="${basedir}/raw_data"
tools="${basedir}/tools/bin"
sourcedir="${basedir}/data/FLAIR_2022-01-05"
outdir="${basedir}/data/salmon_$(date +%Y-%m-%d)" 
logfile="${outdir}/quantify.log"
txomefile="${sourcedir}/transcriptome_ext.fa"

echo "$(date '+DATE: %d/%m/%y%nTIME: %H:%M:%S')" > $logfile
echo "using" >> $logfile
echo $($salmon --version) >> $logfile
echo "minimap2 $("$tools/minimap2" --version)" >> $logfile
echo $("$tools/samtools" --version) >> $logfile

mkdir -p $outdir

for filename in "${rawdata}/batch_${SGE_TASK_ID}/"*.fq; do
  prefix="$(basename "$filename"| cut -d'_' -f1,2)"

  ${tools}/minimap2 -ax map-ont -t 8 -p 0.99 -N 100 -K1G $txomefile $filename \
    | grep -v "tp:A:S" \
    | ${tools}/samtools view -bS -o "${outdir}/${prefix}_map2txome.bam" -

  status=$?
  echo "Minimap2 aligned reads to transcriptome for sample $prefix with exit 
        status $status" >> $logfile
  
  if [[ status -eq 0 ]]; then
    ${tools}/salmon quant -p 8 \
                          --ont \
                          -t $txomefile \
                          -l A \
                          -a "${outdir}/${prefix}_map2txome.bam" \
                          -o "${outdir}/quant_${prefix}"
    
    status=$?
    echo "Salmon quantified reads for sample $prefix with exit status $status" \
      >> $logfile
    
    if [[ status -eq 0 ]]; then 
      mv "${outdir}/quant_${prefix}/quant.sf" \
         "${outdir}/quant_${prefix}/quant_$prefix.sf"
    fi
 fi
done
