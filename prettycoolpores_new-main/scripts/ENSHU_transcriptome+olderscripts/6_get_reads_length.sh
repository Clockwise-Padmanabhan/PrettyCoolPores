# This script gives reads lengths for each sample (to plot reads distribution for example)
#!/bin/bash
#$ -S /bin/bash
#$ -t 1-16
#$ -m a
#$ -M bharath.ananthasubramaniam@hu-berlin.de
#$ -o "$HOME/work_lies/logs"
#$ -j yes

rawdata="$HOME/work_lies/raw_data"
outdir="$HOME/work_lies/data/Read_lengths_$(date +%Y-%m-%d)"
logfile="${outdir}/read_length.log"

mkdir -p $outdir
echo "$(date '+DATE: %d/%m/%y%nTIME: %H:%M:%S')" > $logfile

filenames=()
for filename in "${rawdata}"/batch_{1,2}/*.fq; do
  filenames+=( "$filename" )
done

sample=$((SGE_TASK_ID - 1))

prefix="$(basename "${filenames[$sample]}"| cut -d'_' -f1,2)"

cat ${filenames[$sample]} \
  | perl -ne '$s=<>;<>;<>;chomp($s);print length($s)."\n";' \
  > "${outdir}/${prefix}.readlengths.txt"

status=$?
echo "Read lengths of sample $prefix computed with exit status $status" >> $logfile
