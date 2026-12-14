# filter unspliced bedfiles so that score <0.05 0.01 or 0.001


########################################
# K6

for file in ./newnullbedfiles/*_unspliced_*_seekr_hits_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./newnullbedfiles/${base%.bed}_filtered0.05.bed"
done


for file in ./newnullbedfiles/*_unspliced_*_seekr_hits_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.01' "$file" > "./newnullbedfiles/${base%.bed}_filtered0.01.bed"
done

for file in ./newnullbedfiles/*_unspliced_*_seekr_hits_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.001' "$file" > "./newnullbedfiles/${base%.bed}_filtered0.001.bed"
done


# check file with 0 size
find ./newnullbedfiles -type f -name '*.bed' -size 0 -print


# when shuffling with bedtools shuffle the name and score does not change
# so the score in col5 are the same as hits
# filter this way would be the same as filtering on the score of hits


for file in ./newnullshufflebed1/*_seekr_shuffle1_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./newnullshufflebed1/${base%.bed}_filtered0.05.bed"
done

for file in ./newnullshufflebed1/*_seekr_shuffle1_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.01' "$file" > "./newnullshufflebed1/${base%.bed}_filtered0.01.bed"
done

for file in ./newnullshufflebed1/*_seekr_shuffle1_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.001' "$file" > "./newnullshufflebed1/${base%.bed}_filtered0.001.bed"
done


# check file with 0 size
find ./newnullshufflebed1 -type f -name '*.bed' -size 0 -print



for file in ./newnullshufflebed2/*_seekr_shuffle2_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./newnullshufflebed2/${base%.bed}_filtered0.05.bed"
done

for file in ./newnullshufflebed2/*_seekr_shuffle2_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.01' "$file" > "./newnullshufflebed2/${base%.bed}_filtered0.01.bed"
done

for file in ./newnullshufflebed2/*_seekr_shuffle2_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.001' "$file" > "./newnullshufflebed2/${base%.bed}_filtered0.001.bed"
done


# check file with 0 size
find ./newnullshufflebed2 -type f -name '*.bed' -size 0 -print


for file in ./newnullshufflebed3/*_seekr_shuffle3_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./newnullshufflebed3/${base%.bed}_filtered0.05.bed"
done

for file in ./newnullshufflebed3/*_seekr_shuffle3_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.01' "$file" > "./newnullshufflebed3/${base%.bed}_filtered0.01.bed"
done

for file in ./newnullshufflebed3/*_seekr_shuffle3_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.001' "$file" > "./newnullshufflebed3/${base%.bed}_filtered0.001.bed"
done

# check file with 0 size
find ./newnullshufflebed3 -type f -name '*.bed' -size 0 -print


