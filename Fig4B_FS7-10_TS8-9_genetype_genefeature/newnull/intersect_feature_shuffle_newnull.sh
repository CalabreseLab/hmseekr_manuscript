#!/bin/bash
#SBATCH -p general
#SBATCH -N 1
#SBATCH -n 8
#SBATCH --time=10:00:00
#SBATCH --mem=64g

module load bedtools/2.31.1


# Set the folder where your feature bed files are located
FEATURE_FOLDER="/v47_gene_features"  

##############################################
# for p 0.05
# Loop over each feature bed file
echo "Processing p0.05"
for feature in "$FEATURE_FOLDER"/*_filtered.bed; do

	echo "Processing feature file: $feature"
    # Get the base name (without path and .bed extension)
    base_feature=$(basename "$feature" _filtered.bed)
    
    # Create a directory in the current folder named after the feature
    mkdir -p ./newnullshuffledata1_05/rd_${base_feature}
    mkdir -p ./newnullshuffledata2_05/rd_${base_feature}
    mkdir -p ./newnullshuffledata3_05/rd_${base_feature}

    # Define a CSV file with header for this feature
    csv_file="./newnullshuffledata1_05/unsplice_${base_feature}_stats.csv"
    echo "file,overlap,nonoverlap" > "$csv_file"


    echo "shuffle1"
    
    # Loop over each hits bed file in the current directory
    for hits in ./newnullshufflebed1/*_seekr_shuffle1_clean_filtered0.05.bed; do
        hits_base=$(basename "$hits" .bed)
        # Define an output file name; adjust the naming as needed
        output="./newnullshuffledata1_05/rd_${base_feature}/${hits_base}_${base_feature}_intersect.bed"
        
        # Run bedtools intersect with the -c -s option:
        bedtools intersect -a "$hits" -b "$feature" -c -s > "$output"

        # Count rows with an overlap (last column > 0)
        overlap=$(awk '($NF+0)>0 {c++} END {print c+0}' "$output")
        # Count rows without an overlap (last column == 0)
        nonoverlap=$(awk '($NF+0)==0 {c++} END {print c+0}' "$output")
        
        # Append the stats for this hits file to the CSV file
        echo "${hits_base},${overlap},${nonoverlap}" >> "$csv_file"

    done

    echo "shuffle2"
    # Define a CSV file with header for this feature
    csv_file="./newnullshuffledata2_05/unsplice_${base_feature}_stats.csv"
    echo "file,overlap,nonoverlap" > "$csv_file"
    
    # Loop over each hits bed file in the current directory
    for hits in ./newnullshufflebed2/*_seekr_shuffle2_clean_filtered0.05.bed; do
        hits_base=$(basename "$hits" .bed)
        # Define an output file name; adjust the naming as needed
        output="./newnullshuffledata2_05/rd_${base_feature}/${hits_base}_${base_feature}_intersect.bed"
        
        # Run bedtools intersect with the -c -s option:
        bedtools intersect -a "$hits" -b "$feature" -c -s > "$output"


        # Count rows with an overlap (last column > 0)
        overlap=$(awk '($NF+0)>0 {c++} END {print c+0}' "$output")
        # Count rows without an overlap (last column == 0)
        nonoverlap=$(awk '($NF+0)==0 {c++} END {print c+0}' "$output")
        
        # Append the stats for this hits file to the CSV file
        echo "${hits_base},${overlap},${nonoverlap}" >> "$csv_file"

    done

    echo "shuffle3"
    # Define a CSV file with header for this feature
    csv_file="./newnullshuffledata3_05/unsplice_${base_feature}_stats.csv"
    echo "file,overlap,nonoverlap" > "$csv_file"
    
    # Loop over each hits bed file in the current directory
    for hits in ./newnullshufflebed3/*_seekr_shuffle3_clean_filtered0.05.bed; do
        hits_base=$(basename "$hits" .bed)
        # Define an output file name; adjust the naming as needed
        output="./newnullshuffledata3_05/rd_${base_feature}/${hits_base}_${base_feature}_intersect.bed"
        
        # Run bedtools intersect with the -c -s option:
        bedtools intersect -a "$hits" -b "$feature" -c -s > "$output"

        # Count rows with an overlap (last column > 0)
        overlap=$(awk '($NF+0)>0 {c++} END {print c+0}' "$output")
        # Count rows without an overlap (last column == 0)
        nonoverlap=$(awk '($NF+0)==0 {c++} END {print c+0}' "$output")
        
        # Append the stats for this hits file to the CSV file
        echo "${hits_base},${overlap},${nonoverlap}" >> "$csv_file"

    done

done

