# filter unspliced bedfiles so that score <0.05 0.01 or 0.001


########################################
# K6

for file in ./s1bedfiles/*_unspliced_*_seekr_hits_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s1bedfiles/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s1bedfiles -type f -name '*.bed' -size 0 -print


# when shuffling with bedtools shuffle the name and score does not change
# so the score in col5 are the same as hits
# filter this way would be the same as filtering on the score of hits


for file in ./s1shufflebed1/*_seekr_shuffle1_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s1shufflebed1/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s1shufflebed1 -type f -name '*.bed' -size 0 -print



for file in ./s1shufflebed2/*_seekr_shuffle2_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s1shufflebed2/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s1shufflebed2 -type f -name '*.bed' -size 0 -print


for file in ./s1shufflebed3/*_seekr_shuffle3_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s1shufflebed3/${base%.bed}_filtered0.05.bed"
done

# check file with 0 size
find ./s1shufflebed3 -type f -name '*.bed' -size 0 -print

############################################################

for file in ./s2bedfiles/*_unspliced_*_seekr_hits_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s2bedfiles/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s2bedfiles -type f -name '*.bed' -size 0 -print


# when shuffling with bedtools shuffle the name and score does not change
# so the score in col5 are the same as hits
# filter this way would be the same as filtering on the score of hits


for file in ./s2shufflebed1/*_seekr_shuffle1_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s2shufflebed1/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s2shufflebed1 -type f -name '*.bed' -size 0 -print



for file in ./s2shufflebed2/*_seekr_shuffle2_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s2shufflebed2/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s2shufflebed2 -type f -name '*.bed' -size 0 -print


for file in ./s2shufflebed3/*_seekr_shuffle3_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s2shufflebed3/${base%.bed}_filtered0.05.bed"
done

# check file with 0 size
find ./s2shufflebed3 -type f -name '*.bed' -size 0 -print


#######################################################################


for file in ./s3bedfiles/*_unspliced_*_seekr_hits_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s3bedfiles/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s3bedfiles -type f -name '*.bed' -size 0 -print


# when shuffling with bedtools shuffle the name and score does not change
# so the score in col5 are the same as hits
# filter this way would be the same as filtering on the score of hits


for file in ./s3shufflebed1/*_seekr_shuffle1_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s3shufflebed1/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s3shufflebed1 -type f -name '*.bed' -size 0 -print



for file in ./s3shufflebed2/*_seekr_shuffle2_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s3shufflebed2/${base%.bed}_filtered0.05.bed"
done


# check file with 0 size
find ./s3shufflebed2 -type f -name '*.bed' -size 0 -print


for file in ./s3shufflebed3/*_seekr_shuffle3_clean.bed; do
    base=$(basename "$file")
    awk '$5 < 0.05' "$file" > "./s3shufflebed3/${base%.bed}_filtered0.05.bed"
done

# check file with 0 size
find ./s3shufflebed3 -type f -name '*.bed' -size 0 -print

