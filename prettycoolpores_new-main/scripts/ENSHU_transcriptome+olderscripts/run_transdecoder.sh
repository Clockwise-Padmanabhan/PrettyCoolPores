#$ -S /bin/bash
#$ -l s_vmem=16G
#$ -l mem_req=16G
#$ -pe def_slot 4
#$ -m be
#$ -M bharath.ananthasubramaniam@hu-berlin.de
#$ -o "$HOME/work_lies/logs"
#$ -j yes
#$ -cwd

basedir="$HOME/work_lies"
rawdata="${basedir}/raw_data"
tools="${basedir}/tools"
transdecoder="${tools}/TransDecoder-TransDecoder-v5.7.0"
sourcedir="${basedir}/data/FLAIR_2022-01-05"
outdir="${basedir}/results/transdecoder_$(date +%Y-%m-%d)" 
logfile="${outdir}/transdecoder.log"
txomefile="${sourcedir}/transcriptome_ext.fa"
blastdb="uniprot_sprot.db"

mkdir -p $outdir

echo "$(date '+DATE: %d/%m/%y%nTIME: %H:%M:%S')" > $logfile
echo "using" >> $logfile
echo $("${transdecoder}/TransDecoder.LongOrfs" --version) >> $logfile
echo $("${tools}/bin/blastp" -version) >> $logfile

"${tools}/bin/makeblastdb" -in "${rawdata}/uniprot_sprot.fasta" -dbtype prot -input_type fasta -out $blastdb


"${transdecoder}/TransDecoder.LongOrfs" -t $txomefile -S \
					-O $outdir >> $logfile && echo "Long ORF search complete." >> $logfile
"${tools}/bin/blastp" -query "${outdir}/longest_orfs.pep" \
		      -db ${blastdb} \
		      -max_target_seqs 1 -outfmt 6 \
		      -num_threads 8 -evalue 1e-5 > "${outdir}/blastp.outfmt6" && echo "Blast against UNIPROT DB complete." >> $logfile

"${transdecoder}/TransDecoder.Predict" -t $txomefile \
				       --retain_blastp_hits "${outdir}/blastp.outfmt6" \
					-O $outdir  >> $logfile && echo "Prediction of productivity complete." >> $logfile
