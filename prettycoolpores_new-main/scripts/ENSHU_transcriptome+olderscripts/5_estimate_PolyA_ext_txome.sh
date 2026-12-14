# This script uses nanopolish to estimate poly(A) length 


#$ -S /bin/bash
#$ -l s_vmem=32G
#$ -l mem_req=32G
#$ -pe def_slot 8
#$ -m be
#$ -M lies.chikhaoui@ens-lyon.fr
#$ -o "$HOME/work_lies/logs"
#$ -e "$HOME/work_lies/logs"qlogin -l cp
export PATH=~/work_lies/Tools/bin/:${PATH}
export PATH=~/.local/bin:${PATH}
export PATH=/home/lisdac/Master/tools/bin/:${PATH}

#First step for nanopolish polya to work is indexing reads. Can go with the 2nd command if it has already been run

/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT0/fast5_pass_CT0/ /home/ysuzuki/work_lies/raw_data/batch_1/CT0_1_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT0/190813_CT0_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_1/190829_CT4/fast5_pass_CT4/ /home/ysuzuki/work_lies/raw_data/batch_1/CT4_1_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_1/190829_CT4/190829_CT4_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_1/190829_CT8/fast5_pass_CT8/ /home/ysuzuki/work_lies/raw_data/batch_1/CT8_1_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_1/190829_CT8/190829_CT8_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT12/fast5_pass_CT12/ /home/ysuzuki/work_lies/raw_data/batch_1/CT12_1_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT12/190813_CT12_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT16/fast5_pass_CT16/ /home/ysuzuki/work_lies/raw_data/batch_1/CT16_1_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT16/190813_CT16_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT20/fast5_pass_CT20/ /home/ysuzuki/work_lies/raw_data/batch_1/CT20_1_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT20/190813_CT20_sequencing_summary.txt &

/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT0/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/CT0_2_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT0/200512_CT0_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT4/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/CT4_2_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT4/200512_CT4_sequencing_summary.txt 
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT8/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/CT8_2_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT8/200512_CT8_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200511_CT12/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/CT12_2_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200511_CT12/200511_CT12_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT16/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/CT16_2_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT16/200512_CT16_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT20/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/CT20_2_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT20/200512_CT20_sequencing_summary.txt & 

/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT8_1/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/KO8_1_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT8_1/200304_PerKO_CT8_1_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT8_2/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/KO8_2_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT8_2/200304_PerKO_CT8_2_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT20_1/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/KO20_1_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT20_1/200304_PerKO_CT20_1_sequencing_summary.txt &
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish index -d /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT20_2/fast5_pass/ /home/ysuzuki/work_lies/raw_data/batch_2/KO20_2_1d_pass.fq -s /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT20_2/200304_PerKO_CT20_2_sequencing_summary.txt

# Second command is the poly(A) length estimation. Needs sorted bam.

/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_1/CT0_1_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT0-1_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT0-1_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_1/CT4_1_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT4-1_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT4-1_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_1/CT8_1_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT8-1_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT8-1_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_1/CT12_1_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT12-1_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT12-1_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_1/CT16_1_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT16-1_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT16-1_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_1/CT20_1_1d_pass.f --bam=/home/ysuzuki/work_lies/data/CT20-1_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT20-1_polya_results.tsv

/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/CT0_2_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT0-2_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT0-2_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/CT4_2_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT4-2_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT4-2_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/CT8_2_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT8-2_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT8-2_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/CT12_2_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT12-2_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT12-2_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/CT16_2_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT16-2_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT16-2_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/CT20_2_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/CT20-2_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/CT20-2_polya_results.tsv

/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/KO8_1_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/KO8-1_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/KO8-1_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/KO8_2_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/KO8-2_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/KO8-2_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/KO20_1_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/KO20-1_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/KO20-1_polya_results.tsv
/home/ysuzuki/work_lies/Tools/nanopolish/nanopolish polya --threads=8 --reads=/home/ysuzuki/work_lies/raw_data/batch_2/KO20_2_1d_pass.fq --bam=/home/ysuzuki/work_lies/data/KO20-2_map2txome_sort.bam --genome=/home/ysuzuki/work_lies/raw_data/transcriptome_ext.fa > /home/ysuzuki/work_lies/data/PolyA/KO20-2_polya_results.tsv
