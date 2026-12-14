#!/bin/bash


#########################################################################################################
# submit for k=6 for XNM chunks

module load python/3.12.1


# check out files
for f in slurm*.out; do
  [ -e "$f" ] || continue
  tail -n 1 -- "$f" | grep -Fxq 'Kmer counts for null sequences saved' || echo "$f"
done


# Directory to store the output
base_dir="/seqstosummary/gridsearch6"

# Loop through all files containing 'int' or 'chk' in their names
for fasta_file in *{int,chk}*.fa; do
    # XIST int1239 is short and nees special li and la
    if [[ ! $fasta_file =~ int(1|2|3|9)\.fa$ ]]; then
        # Extract the filename without the extension
        filename=$(basename "$fasta_file" .fa)

        # Construct the name and dir arguments
        job_name="${filename}"
        job_dir="${base_dir}/gridsearch_${filename}/"

        # Submit the job
        sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf '${fasta_file}' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 200 -la 6000 -name '${job_name}' -dir '${job_dir}' -a 'ATCG'"
    fi
done

# 41 jobs
# 7025-7072



# manually submit for Xist repeat as we need to change the li and la argument

module load python/3.12.1



# manually submit for short queries as we need to change the li and la argument


sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTrA.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 100 -la 1800 -name 'XISTrA' -dir '/gridsearch6/gridsearch_XISTrA/' -a 'ATCG'"


sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTrB1.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 25 -la 800 -name 'XISTrB1' -dir '/gridsearch6/gridsearch_XISTrB1/' -a 'ATCG'"

sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTrB2.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 25 -la 1000 -name 'XISTrB2' -dir '/gridsearch6/gridsearch_XISTrB2/' -a 'ATCG'"


sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTrD.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 200 -la 6000 -name 'XISTrD' -dir '/gridsearch6/gridsearch_XISTrD/' -a 'ATCG'"


sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTrE.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 150 -la 2800 -name 'XISTrE' -dir '/gridsearch6/gridsearch_XISTrE/' -a 'ATCG'"

sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTrF.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 200 -la 6000 -name 'XISTrF' -dir '/gridsearch6/gridsearch_XISTrF/' -a 'ATCG'"


sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTint1.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 75 -la 1500 -name 'XISTint1' -dir '/gridsearch6/gridsearch_XISTint1/' -a 'ATCG'"


sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTint2.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 25 -la 1000 -name 'XISTint2' -dir '/gridsearch6/gridsearch_XISTint2/' -a 'ATCG'"


sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTint3.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 185 -la 3000 -name 'XISTint3' -dir '/gridsearch6/gridsearch_XISTint3/' -a 'ATCG'"


sbatch -p general --time=2-0 -n 8 -N 1 --mem=128g --wrap="hmseekr_gridsearch -qf 'XISTint9.fa' -nf '../v47_filtered_ot1fixed_unspliced.fa' -pool '../v47_filtered_ot1fixed_combined.fa' -bkgf '../v47.lncRNA.can.500.nodup.OT1fixed.fa' -k 6 -ql 0.9,0.99,0.03 -nl 0.9,0.99,0.03 -step -fc findhits_condE -li 145 -la 2500 -name 'XISTint9' -dir '/gridsearch6/gridsearch_XISTint9/' -a 'ATCG'"

# 41+10 total

