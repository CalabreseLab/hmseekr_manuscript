#!/bin/bash
#SBATCH -p general
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --time=1-0
#SBATCH --mem=150g

### k6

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

    seed_s1=$(seed_for "$base_seed" "${xnmfilename}")


    bedtools shuffle -i "./k6bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_hits.bed" -g ../hg38_filtered.fa.fai -incl ./v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s1" > "./k6bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_ck.bed"

  
done




base_seed=52

# Loop through each file name
for xnmfilename in "${xnmfiles[@]}"
do

    # Print the current filename
    echo "Processing file: $xnmfilename"

    seed_s1=$(seed_for "$base_seed" "${xnmfilename}")

    bedtools shuffle -i "./k6bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_hits.bed" -g ../hg38_filtered.fa.fai -incl ./v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s1" > "./k6bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_6_viterbi_seekr_ck2.bed"

  
done



### k4 and k5

module load bedtools/2.31.1

# run under /work/users/s/h/shuang9/HMM/seqstosummary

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

    seed_s1=$(seed_for "$base_seed" "${xnmfilename}:k5")
    seed_s2=$(seed_for "$base_seed" "${xnmfilename}:k4")


    bedtools shuffle -i "./k5bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_5_viterbi_seekr_hits.bed" -g ../hg38_filtered.fa.fai -incl ./v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s1" > "./k5bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_5_viterbi_seekr_ck.bed"

    bedtools shuffle -i "./bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_4_viterbi_seekr_hits.bed" -g ../hg38_filtered.fa.fai -incl ./v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s2" > "./bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_4_viterbi_seekr_ck.bed"

  
done




base_seed=52

# Loop through each file name
for xnmfilename in "${xnmfiles[@]}"
do

    # Print the current filename
    echo "Processing file: $xnmfilename"

    seed_s1=$(seed_for "$base_seed" "${xnmfilename}:k5")
    seed_s2=$(seed_for "$base_seed" "${xnmfilename}:k4")

    bedtools shuffle -i "./k5bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_5_viterbi_seekr_hits.bed" -g ../hg38_filtered.fa.fai -incl ./v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s1" > "./k5bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_5_viterbi_seekr_ck2.bed"

    bedtools shuffle -i "./bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_4_viterbi_seekr_hits.bed" -g ../hg38_filtered.fa.fai -incl ./v47_filtered_ot1fixed_unspliced.bed -seed "$seed_s2" > "./bedfiles/tsc_condE_newpool_unspliced_${xnmfilename}_4_viterbi_seekr_ck2.bed"

  
done



