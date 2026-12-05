#!/bin/bash
set -euo pipefail

# Load necessary modules
module load Python/3.11.2

# Define directories (edit to match your environment)
PROJECT="/path/to/project"
FASTQ="/path/to/raw_fastq"
QC="$PROJECT/QC"

# Basecalling modes and the tag used in the file names
MODES=(Fast HAC SUP)
declare -A TAG=( [Fast]=fast [HAC]=high [SUP]=super )
# Extra fastplong arguments per mode (-q 15 is the default, used for Fast)
declare -A QUAL_ARG=( [Fast]="" [HAC]="-q 20" [SUP]="-q 20" )

# Preprocess FASTQ files
# Trim the adapters and the first 25 bases
# -w number of threads
# -f cut in front
# -l minimum length
# -q minimum mean quality
echo "$(date): Preprocessing FASTQ files with fastplong"
for M in "${MODES[@]}"; do
    T=${TAG[$M]}
    mkdir -p "$QC/$M/fastplong"

    # shellcheck disable=SC2086
    fastplong \
        -i "$FASTQ/targeted_${T}_fc.fastq.gz" \
        -o "$QC/$M/preprocess_${T}_fastq.gz" \
        -h "$QC/$M/fastplong/report.html" \
        -j "$QC/$M/fastplong/report.json" \
        -w 16 \
        -f 25 \
        -l 75 \
        ${QUAL_ARG[$M]}
done

echo "$(date): FASTQ preprocessing completed."
