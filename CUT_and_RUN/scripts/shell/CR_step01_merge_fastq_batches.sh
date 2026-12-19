#!/bin/bash

###############################################################################
# Script: CR_step01_merge_fastq_batches.sh
# Purpose: Merge multiple FASTQ.gz files in subfolders for batch sequencing
# Usage:
#   - Set base_dir to the parent directory containing CR_1 ... CR_8 subfolders
#   - Script merges all *_1.fq.gz into merged_CR_${i}_1.fq.gz and *_2.fq.gz
#   - Outputs status for each sample
###############################################################################

set -e  # Exit immediately if a command fails.

# Modify as appropriate:
base_dir="/path/to/raw_data_directory"

shopt -s nullglob

for i in {1..8}; do
    subdir="$base_dir/CR_$i"
    if [ ! -d "$subdir" ]; then
        echo "Directory $subdir does not exist. Skipping."
        continue
    fi

    for mate in 1 2; do
        output="$subdir/merged_CR_${i}_${mate}.fq.gz"
        inputs=()
        for input in "$subdir"/*_"$mate".fq.gz; do
            if [[ "$input" != "$subdir"/merged_CR_* ]]; then
                inputs+=("$input")
            fi
        done

        if [ "${#inputs[@]}" -eq 0 ]; then
            echo "No mate $mate FASTQ files found in $subdir"
            continue
        fi

        temporary_output=$(mktemp "$output.XXXXXX")
        trap 'rm -f "$temporary_output"' EXIT
        cat "${inputs[@]}" > "$temporary_output"
        mv -f "$temporary_output" "$output"
        trap - EXIT
        echo "Merged mate $mate reads into $output"
    done
done
