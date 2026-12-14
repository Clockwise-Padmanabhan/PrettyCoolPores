rawdata="/archive/data/hgc0708/Lies/Fast5/batch_2"

for i in {0..20..4}; do
  if [[ i -eq 12 ]]; then
    cp "$rawdata/200511_CT${i}/1d_pass.fq" \
         "../raw_data/batch_2/CT${i}_2_1d_pass.fq" &
  else cp "$rawdata/200512_CT${i}/1d_pass.fq" \
            "../raw_data/batch_2/CT${i}_2_1d_pass.fq" &
  fi
done

for i in 8 20; do
  cp "$rawdata/200304_PerKO_CT${i}_1/1d_pass.fq" \
       "../raw_data/batch_2/KO${i}_1_1d_pass.fq" &
  cp "$rawdata/200304_PerKO_CT${i}_2/1d_pass.fq" \
       "../raw_data/batch_2/KO${i}_2_1d_pass.fq" &
done
