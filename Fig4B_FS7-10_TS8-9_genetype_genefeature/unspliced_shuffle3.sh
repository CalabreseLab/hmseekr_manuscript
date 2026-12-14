#!/bin/bash
#SBATCH -p general
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --time=1-0
#SBATCH --mem=50g


module load bedtools/2.31.1


##### k4
# filter to keep chr 1-22XY
for file in /XNMgenefeature/bedfiles/*.bed; do
    base=$(basename "$file" .bed)
    grep -E '^chr([1-9]|1[0-9]|2[0-2]|X|Y)\b' "$file" > "${base}_clean.bed"
done


# Loop through each file name
for file in ./bedfiles/tsc_condE_newpool_unspliced*.bed; do
    # Print the current filename
    echo "shuffle: $file"

    base=$(basename "$file" _hits_clean.bed)
    
    bedtools shuffle -i "$file" -g ../hg38_filtered.fa.fai -incl v47_filtered_ot1fixed_unspliced_clean.bed > "./shufflebed1/${base}_shuffle1_clean.bed"

    bedtools shuffle -i "$file" -g ../hg38_filtered.fa.fai -incl v47_filtered_ot1fixed_unspliced_clean.bed > "./shufflebed2/${base}_shuffle2_clean.bed"

    bedtools shuffle -i "$file" -g ../hg38_filtered.fa.fai -incl v47_filtered_ot1fixed_unspliced_clean.bed > "./shufflebed3/${base}_shuffle3_clean.bed"
  
done


##### k6
# filter to keep chr 1-22XY
for file in /XNMgenefeature/k6bedfiles/*.bed; do
    base=$(basename "$file" .bed)
    grep -E '^chr([1-9]|1[0-9]|2[0-2]|X|Y)\b' "$file" > "${base}_clean.bed"
done


for file in ./k6bedfiles/tsc_condE_newpool_unspliced*.bed; do
    # Print the current filename
    echo "shuffle: $file"

    base=$(basename "$file" _hits_clean.bed)
    
    bedtools shuffle -i "$file" -g ../hg38_filtered.fa.fai -incl v47_filtered_ot1fixed_unspliced_clean.bed > "./k6shufflebed1/${base}_shuffle1_clean.bed"

    bedtools shuffle -i "$file" -g ../hg38_filtered.fa.fai -incl v47_filtered_ot1fixed_unspliced_clean.bed > "./k6shufflebed2/${base}_shuffle2_clean.bed"

    bedtools shuffle -i "$file" -g ../hg38_filtered.fa.fai -incl v47_filtered_ot1fixed_unspliced_clean.bed > "./k6shufflebed3/${base}_shuffle3_clean.bed"
  
done

