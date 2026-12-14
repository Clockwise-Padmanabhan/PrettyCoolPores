rawdata="/archive/data/hgc0708/Lies/Fast5/batch_1"

mkdir -p ../raw_data/batch_1/

for i in 0 12 16 20; do
  cp "$rawdata/190813_CT${i}/1d_pass.fq" "../raw_data/batch_1/CT${i}_1_1d_pass.fq" &
done

for i in 4 8; do
  cp "$rawdata/190829_CT${i}/1d_pass.fq" "../raw_data/batch_1/CT${i}_1_1d_pass.fq" &
done
