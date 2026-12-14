#!/bin/bash
#SBATCH -p general
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --time=10:00:00
#SBATCH --mem=96g


module load bedtools/2.31.1


# List of file names

xheaders=('XISTint1' 'XISTrA' 'XISTrF' 'XISTint2' 'XISTrB1' 'XISTint3' 'XISTrB2' 'XISTint4' 'XISTint5' 'XISTrD' 'XISTint6' 'XISTint7' 'XISTint8' 'XISTint9' 'XISTrE' 'XISTint10' 'XISTint11' 'XISTint12' 'XISTint13' 'XISTint14')

nheaders=$(seq -f "NEAT1chk%g" 1 22)
mheaders=$(seq -f "MALAT1chk%g" 1 9)


# Combine all headers into a single list
xnmfiles=( "${xheaders[@]}" $(echo $nheaders) $(echo $mheaders))

base_seed=42

seed_for() {
    local base_seed="$1"
    local key="$2"
    local hex

    hex=$(printf '%s' "${base_seed}:${key}" | sha256sum | cut -c1-8)
    echo $((16#$hex))
}

# Loop through each file name
for xnmfilename in "${xnmfiles[@]}"
do

    # Print the current filename
    echo "Processing file: $xnmfilename"

    seed_s1=$(seed_for "$base_seed" "${xnmfilename}:s1")
    seed_s2=$(seed_for "$base_seed" "${xnmfilename}:s2")
    seed_s3=$(seed_for "$base_seed" "${xnmfilename}:s3")
    

    bedtools shuffle -i "./s1bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_hits_clean.bed" -g ../../hg38_filtered.fa.fai -incl ../v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s1" > "./s1bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_ck.bed"

    bedtools shuffle -i "./s2bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_hits_clean.bed" -g ../../hg38_filtered.fa.fai -incl ../v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s2" > "./s2bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_ck.bed"

    bedtools shuffle -i "./s3bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_hits_clean.bed" -g ../../hg38_filtered.fa.fai -incl ../v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s3" > "./s3bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_ck.bed"

  
done


