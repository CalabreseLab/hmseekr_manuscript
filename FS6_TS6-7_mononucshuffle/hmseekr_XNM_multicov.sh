#!/bin/bash

module load bedtools/2.31.1


ls *_sorted.bam > multicov_files_list_XNM.txt


bam_files=$(cat multicov_files_list_XNM.txt | tr '\n' ' ')



for file in ../seqstosummary/monoshuffle/s1bedfiles/*.bed
do
    base=$(basename "$file" .bed)
    sbatch -p general --time=1-0 -n 8 -N 1 --mem=64g -o "../seqstosummary/monoshuffle/s1multicov/${base}_multicov.out" --wrap="bedtools multicov -s -D -bams $bam_files -bed $file"

done



for file in ../seqstosummary/monoshuffle/s2bedfiles/*.bed
do
    base=$(basename "$file" .bed)
    sbatch -p general --time=1-0 -n 8 -N 1 --mem=64g -o "../seqstosummary/monoshuffle/s2multicov/${base}_multicov.out" --wrap="bedtools multicov -s -D -bams $bam_files -bed $file"

done



for file in ../seqstosummary/monoshuffle/s3bedfiles/*.bed
do
    base=$(basename "$file" .bed)
    sbatch -p general --time=1-0 -n 8 -N 1 --mem=64g -o "../seqstosummary/monoshuffle/s3multicov/${base}_multicov.out" --wrap="bedtools multicov -s -D -bams $bam_files -bed $file"

done
