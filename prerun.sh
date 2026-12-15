#!/usr/bin/env bash

set -euo pipefail

# Step 1: Find *.case files
shopt -s nullglob
case_files=( *.case )
shopt -u nullglob

# Step 2: Check how many were found
count=${#case_files[@]}

if [[ "$count" -eq 0 ]]; then
    echo "Error: No .case files found in the directory." >&2
    exit 1
elif [[ "$count" -gt 1 ]]; then
    echo "Error: Multiple .case files found. Ensure only one file exists." >&2
    printf '%s\n' "${case_files[@]}"
    exit 1
fi

# Step 3: Exactly one file
case_file="${case_files[0]}"
echo "Found case file: $case_file"

# Step 4: create results folder based on filename (without extension)
case_name="${case_file%.case}"
results_dir="${case_name}_results"

# Check if directory exists
if [[ -d "$results_dir" ]]; then
    read -rp "Directory '$results_dir' already exists. Continue and possibly overwrite contents? [y/N]: " answer
    case "$answer" in
        [yY]|[yY][eE][sS])
            echo "Continuing..."
            ;;
        *)
            echo "Aborting."
            exit 1
            ;;
    esac
else
    mkdir -p "$results_dir"
    echo "Created results directory: $results_dir"
fi

# Step 5: Run Python scripts: solve Cantera flame and estimate number of seeds
python flame.py $case_file
echo "Flame results file saved!"
nucl_method=$(awk '$1=="nucl_method"{print $2}' "$case_file")
case "${nucl_method:-cnt}" in
    cnt)     python SRC/nuclest.py "$case_file" ;;
    kinetic) python SRC/nuclkin.py "$case_file" ;;
    *) echo "Error: unknown nucl_method '$nucl_method' (cnt or kinetic)" >&2; exit 1 ;;
esac
echo "Number of seeds estimated and saved to file!"

# Step 6: Copy the case file, T-of-x and so on
cp $case_file $results_dir
cp T_of_x* $results_dir
