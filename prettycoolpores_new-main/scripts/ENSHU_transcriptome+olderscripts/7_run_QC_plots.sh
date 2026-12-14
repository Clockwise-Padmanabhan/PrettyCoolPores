
#$ -S /bin/bash
#$ -l s_vmem=32G
#$ -l mem_req=32G
#$ -pe def_slot 4
#$ -m bea
#$ -M lies.chikhaoui@ens-lyon.fr
#$ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
#$ -e /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/

source ~/work_lies/.envs/bin/activate

NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT0/190813_CT0_sequencing_summary.txt -t 4 --plots --legacy hex -p CT0_1_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_1/190829_CT4/190829_CT4_sequencing_summary.txt -t 4 --plots --legacy hex -p CT4_1_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_1/190829_CT8/190829_CT8_sequencing_summary.txt -t 4 --plots --legacy hex -p CT8_1_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT12/190813_CT12_sequencing_summary.txt -t 4 --plots --legacy hex -p CT12_1_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT16/190813_CT16_sequencing_summary.txt -t 4 --plots --legacy hex -p CT16_1_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_1/190813_CT20/190813_CT20_sequencing_summary.txt -t 4 --plots --legacy hex -p CT20_1_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT0/200512_CT0_sequencing_summary.txt -t 4 --plots --legacy hex -p CT0_2_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT4/200512_CT4_sequencing_summary.txt -t 4 --plots --legacy hex -p CT4_2_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT8/200512_CT8_sequencing_summary.txt -t 4 --plots --legacy hex -p CT8_2_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200511_CT12/200511_CT12_sequencing_summary.txt -t 4 --plots --legacy hex -p CT12_2_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT16/200512_CT16_sequencing_summary.txt -t 4 --plots --legacy hex -p CT16_2_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200512_CT20/200512_CT20_sequencing_summary.txt -t 4 --plots --legacy hex -p CT20_2_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT20_1/200304_PerKO_CT20_1_sequencing_summary.txt -t 4 --plots --legacy hex -p KO20_1_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT20_2/200304_PerKO_CT20_2_sequencing_summary.txt -t 4 --plots --legacy hex -p KO20_2_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT8_1/200304_PerKO_CT8_1_sequencing_summary.txt -t 4 --plots --legacy hex -p KO8_1_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
NanoPlot --summary /archive/data/hgc0708/Lies/Fast5/batch_2/200304_PerKO_CT8_2/200304_PerKO_CT8_2_sequencing_summary -t 4 --plots --legacy hex -p KO8_2_ -o /home/ysuzuki/work_lies/results/NanoPlot_2022_01_17/
