#$ -S /bin/bash
#$ -l s_vmem=8G
#$ -l mem_req=8G
#$ -pe def_slot 8
#$ -m be
#$ -M lies.chikhaoui@ens-lyon.fr


export PATH=~/work_lies/Tools/bin/:${PATH}
export PATH=~/.local/bin:${PATH}
export PATH=/home/lisdac/Master/tools/bin/:${PATH}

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

