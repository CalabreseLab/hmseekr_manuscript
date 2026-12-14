# run poolshuffle.py

module load python/3.12.1

sbatch -p general --time=2:00:00 --mem=96g --wrap="python3 poolshuffle.py v47_filtered_ot1fixed_unspliced.fa v47_filtered_ot1fixed_unspliced_s1.fa 42"

sbatch -p general --time=2:00:00 --mem=96g --wrap="python3 poolshuffle.py v47_filtered_ot1fixed_unspliced.fa v47_filtered_ot1fixed_unspliced_s2.fa 142"

sbatch -p general --time=2:00:00 --mem=96g --wrap="python3 poolshuffle.py v47_filtered_ot1fixed_unspliced.fa v47_filtered_ot1fixed_unspliced_s3.fa 542"





sbatch -p general --time=2:00:00 --mem=96g --wrap="python3 poolshuffle.py v47_filtered_ot1fixed_combined.fa v47_filtered_ot1fixed_combined_s1.fa 42"

sbatch -p general --time=2:00:00 --mem=96g --wrap="python3 poolshuffle.py v47_filtered_ot1fixed_combined.fa v47_filtered_ot1fixed_combined_s2.fa 142"

sbatch -p general --time=2:00:00 --mem=96g --wrap="python3 poolshuffle.py v47_filtered_ot1fixed_combined.fa v47_filtered_ot1fixed_combined_s3.fa 542"


