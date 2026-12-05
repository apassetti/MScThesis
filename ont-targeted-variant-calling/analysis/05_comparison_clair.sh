#!/bin/bash
set -euo pipefail

# Load necessary modules
module load bcftools

# Define input files (edit to match your environment)
PROJECT="/path/to/project"
OUTPUT="$PROJECT/Analysis/05_Comparison_Clair/bcftools_isec_snps"
OUTPUT_CURATED="$PROJECT/Analysis/05_Comparison_Clair/curated_snps"
VCF_NS="$PROJECT/Output/SUP/snpEff/clair3.snps.clinvar.annotated.vcf.gz"
VCF_OS="$PROJECT/Output/SUP/snpEff/old_clair3.snps.clinvar.annotated.vcf.gz"

# Make directories
mkdir -p $OUTPUT
mkdir -p $OUTPUT_CURATED

# Compare vcf variants between old and new model
# bcftools isec output files: 0000 = private to old, 0001 = private to new,
# 0002 = shared (records from old), 0003 = shared (records from new)
bcftools isec $VCF_OS $VCF_NS -p $OUTPUT

NAMES=(old_clair3_unique_snps clair3_unique_snps shared_old_snps shared_new_snps)
LABELS=("Old Clair3 unique SNPs" "New Clair3 unique SNPs" "Shared Old SNPs" "Shared New SNPs")

# Curate variants
for i in "${!NAMES[@]}"; do
  awk '!/^##/ { if ($0 ~ /^#CHROM/) sub(/^#/, "", $1); print }' \
      "$OUTPUT/000${i}.vcf" > "$OUTPUT_CURATED/${NAMES[$i]}.tsv"
done

# Compare number of variants in each category
{
  echo "SNPs Comparison Summary:"
  for i in "${!NAMES[@]}"; do
    echo "${LABELS[$i]}: $(wc -l < "$OUTPUT_CURATED/${NAMES[$i]}.tsv")"
  done
} > "$OUTPUT_CURATED/summary.txt"

echo "Comparison and curation completed."
