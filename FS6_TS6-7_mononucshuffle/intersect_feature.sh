#!/bin/bash
#SBATCH -p general
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --time=10:00:00
#SBATCH --mem=50g

module load bedtools/2.31.1


# Set the folder where your feature bed files are located
FEATURE_FOLDER=".v47_gene_features"  

# for p 0.05 files
# Loop over each feature bed file
for feature in "$FEATURE_FOLDER"/*_filtered.bed; do

	echo "Processing feature file: $feature"
    # Get the base name (without path and .bed extension)
    base_feature=$(basename "$feature" _filtered.bed)
    
    # Create a directory in the current folder named after the feature
    mkdir -p ./s1realdata05/rd_${base_feature}

    # Define a CSV file with header for this feature
    csv_file="./s1realdata05/unsplice_${base_feature}_stats.csv"
    echo "file,overlap,nonoverlap" > "$csv_file"
    
    # Loop over each hits bed file in the current directory
    for hits in ./XKNMgenefeature/s1bedfiles/*_unspliced_*_seekr_hits_clean_filtered0.05.bed; do
        hits_base=$(basename "$hits" .bed)
        # Define an output file name; adjust the naming as needed
        output="./s1realdata05/rd_${base_feature}/${hits_base}_${base_feature}_intersect.bed"
        
        # Run bedtools intersect with the -c -s option:
        # -c For each entry in A, report the number of hits in B that overlaps at least 1bp. Reports 0 for A entries that have no overlap with B.
        # -s Force “strandedness”. That is, only report hits in B that overlap A on the same strand. 
        bedtools intersect -a "$hits" -b "$feature" -c -s > "$output"

        # Count rows with an overlap (last column > 0)
        overlap=$(awk '($NF+0)>0 {c++} END {print c+0}' "$output")
        # Count rows without an overlap (last column == 0)
        nonoverlap=$(awk '($NF+0)==0 {c++} END {print c+0}' "$output")
        
        # Append the stats for this hits file to the CSV file
        echo "${hits_base},${overlap},${nonoverlap}" >> "$csv_file"


    done
done





# for p 0.05 files
# Loop over each feature bed file
for feature in "$FEATURE_FOLDER"/*_filtered.bed; do

    echo "Processing feature file: $feature"
    # Get the base name (without path and .bed extension)
    base_feature=$(basename "$feature" _filtered.bed)
    
    # Create a directory in the current folder named after the feature
    mkdir -p ./s2realdata05/rd_${base_feature}

    # Define a CSV file with header for this feature
    csv_file="./s2realdata05/unsplice_${base_feature}_stats.csv"
    echo "file,overlap,nonoverlap" > "$csv_file"
    
    # Loop over each hits bed file in the current directory
    for hits in ./XKNMgenefeature/s2bedfiles/*_unspliced_*_seekr_hits_clean_filtered0.05.bed; do
        hits_base=$(basename "$hits" .bed)
        # Define an output file name; adjust the naming as needed
        output="./s2realdata05/rd_${base_feature}/${hits_base}_${base_feature}_intersect.bed"
        
        # Run bedtools intersect with the -c -s option:
        # -c For each entry in A, report the number of hits in B that overlaps at least 1bp. Reports 0 for A entries that have no overlap with B.
        # -s Force “strandedness”. That is, only report hits in B that overlap A on the same strand. 
        bedtools intersect -a "$hits" -b "$feature" -c -s > "$output"

        # Count rows with an overlap (last column > 0)
        overlap=$(awk '($NF+0)>0 {c++} END {print c+0}' "$output")
        # Count rows without an overlap (last column == 0)
        nonoverlap=$(awk '($NF+0)==0 {c++} END {print c+0}' "$output")
        
        # Append the stats for this hits file to the CSV file
        echo "${hits_base},${overlap},${nonoverlap}" >> "$csv_file"


    done
done






# for p 0.05 files
# Loop over each feature bed file
for feature in "$FEATURE_FOLDER"/*_filtered.bed; do

    echo "Processing feature file: $feature"
    # Get the base name (without path and .bed extension)
    base_feature=$(basename "$feature" _filtered.bed)
    
    # Create a directory in the current folder named after the feature
    mkdir -p ./s3realdata05/rd_${base_feature}

    # Define a CSV file with header for this feature
    csv_file="./s3realdata05/unsplice_${base_feature}_stats.csv"
    echo "file,overlap,nonoverlap" > "$csv_file"
    
    # Loop over each hits bed file in the current directory
    for hits in ./XKNMgenefeature/s3bedfiles/*_unspliced_*_seekr_hits_clean_filtered0.05.bed; do
        hits_base=$(basename "$hits" .bed)
        # Define an output file name; adjust the naming as needed
        output="./s3realdata05/rd_${base_feature}/${hits_base}_${base_feature}_intersect.bed"
        
        # Run bedtools intersect with the -c -s option:
        # -c For each entry in A, report the number of hits in B that overlaps at least 1bp. Reports 0 for A entries that have no overlap with B.
        # -s Force “strandedness”. That is, only report hits in B that overlap A on the same strand. 
        bedtools intersect -a "$hits" -b "$feature" -c -s > "$output"

        # Count rows with an overlap (last column > 0)
        overlap=$(awk '($NF+0)>0 {c++} END {print c+0}' "$output")
        # Count rows without an overlap (last column == 0)
        nonoverlap=$(awk '($NF+0)==0 {c++} END {print c+0}' "$output")
        
        # Append the stats for this hits file to the CSV file
        echo "${hits_base},${overlap},${nonoverlap}" >> "$csv_file"


    done
done
