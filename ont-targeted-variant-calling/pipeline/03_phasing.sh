#!/bin/bash
set -euo pipefail

# Load necessary modules
module load samtools/1.17
module load singularity
module load htslib/1.4

# Define paths (edit to match your environment)
PROJECT="/path/to/project"
TOOLS="/path/to/tools"
REF_DIR="/path/to/reference"
REF_PHASING="$REF_DIR/GRCh38.primary_assembly.genome.fa"
PHASING="$PROJECT/Phasing"
BED="$PROJECT/target_regions.bed"
ALIGN="$PROJECT/BAM"
OUTPUT="$PROJECT/Output"

# Define tools path
WHATSHAP_CONTAINER="$TOOLS/WhatsHap/whatshap.sif"

# Basecalling modes and the tag used in the file names
MODES=(Fast HAC SUP)
declare -A TAG=( [Fast]=fast [HAC]=high [SUP]=super )

# Create output directories if they don't exist
for M in "${MODES[@]}"; do
  mkdir -p "$PHASING/Output/$M/Haplotypes" "$PHASING/Output/$M/Clair3_PHASING"
done

for M in "${MODES[@]}"; do
  T=${TAG[$M]}
  m=${M,,}   # lowercase mode name used in file names
  OUT="$PHASING/Output/$M"
  VCF_PHASING="$OUT/Clair3_PHASING"
  WH_BIND="/usr/lib/locale/:/usr/lib/locale/,${WHATSHAP_CONTAINER}:${WHATSHAP_CONTAINER},${PROJECT}:${PROJECT},${REF_DIR}:${REF_DIR},${OUT}:${OUT}"

  # ------------------------#
  # Haplotagging and Phasing
  # ------------------------#

  # 1- Extract roi from bam file
  echo "[$M] Extracting region of interest from BAM file"
  samtools view -b -L "$BED" -o "$OUT/region_${m}.bam" "$ALIGN/$M/targeted_${T}.bam" -@ "24"
  samtools index "$OUT/region_${m}.bam"

  # 2- Phase VCF using WhatsHap
  echo "[$M] Phasing VCF using WhatsHap"
  singularity exec -B "$WH_BIND" ${WHATSHAP_CONTAINER} \
      whatshap phase --reference "$REF_PHASING" \
      -o "$VCF_PHASING/phased_${m}.vcf" \
      --ignore-read-groups \
      "$OUTPUT/$M/snpEff/clair3.snps.clinvar.annotated.vcf.gz" \
      "$OUT/region_${m}.bam"

  # Compress and index the phased VCF
  bgzip -c "$VCF_PHASING/phased_${m}.vcf" > "$VCF_PHASING/phased_${m}.vcf.gz"
  tabix -p vcf "$VCF_PHASING/phased_${m}.vcf.gz"

  # 3- Haplotag the reads
  echo "[$M] Haplotagging the reads"
  singularity exec -B "$WH_BIND" ${WHATSHAP_CONTAINER} \
      whatshap haplotag --output "$OUT/haplotag.bam" \
      -r "$REF_PHASING" \
      --ignore-read-groups \
      "$VCF_PHASING/phased_${m}.vcf.gz" \
      "$OUT/region_${m}.bam"
  samtools index "$OUT/haplotag.bam"

  # 4- Split bam file into haplotypes
  echo "[$M] Splitting BAM file into haplotypes"
  for HP in 1 2; do
    samtools view -h "$OUT/haplotag.bam" | awk -v hp="HP:i:$HP" 'substr($0,1,1)=="@" || index($0,hp)' | samtools view -b -o "$OUT/Haplotypes/hap${HP}.bam" -
    samtools index "$OUT/Haplotypes/hap${HP}.bam"
  done
  # optional: untagged / ambiguous reads
  samtools view -h "$OUT/haplotag.bam" | awk 'substr($0,1,1)=="@" || !(/HP:i:1/ || /HP:i:2/)' | samtools view -b -o "$OUT/Haplotypes/hap_unknown.bam" -
  samtools index "$OUT/Haplotypes/hap_unknown.bam"
done

echo "Phasing and haplotagging completed successfully."
