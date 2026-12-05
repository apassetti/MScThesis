#!/bin/bash
set -euo pipefail

# Define directories (edit to match your environment)
PROJECT="/path/to/project"
OUTPUT="$PROJECT/Output"
CURATED="$PROJECT/Analysis/00_Curated"

# Basecalling modes and the tag used in the file names
MODES=(Fast HAC SUP)
declare -A TAG=( [Fast]=fast [HAC]=high [SUP]=super )

# Remove header lines from VCF files (the #CHROM line is kept, without the leading '#')
echo "Removing header lines from VCF files"
for M in "${MODES[@]}"; do
  T=${TAG[$M]}
  mkdir -p "$CURATED/$M"

  gunzip -c "$OUTPUT/$M/vcf/bcftools/filtered_targeted_${T}_snps.rs.vcf.gz" | awk '!/^##/ { if ($0 ~ /^#CHROM/) sub(/^#/, "", $1); print }' > "$CURATED/$M/bcftools_curated.vcf"
  gunzip -c "$OUTPUT/$M/vcf/clair3/filtered_clair3_snps.rs.vcf.gz" | awk '!/^##/ { if ($0 ~ /^#CHROM/) sub(/^#/, "", $1); print }' > "$CURATED/$M/clair3_curated.vcf"
done

echo "Curated files created in $CURATED"
