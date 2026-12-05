#!/bin/bash
set -euo pipefail

# Load necessary modules
module load samtools/1.17
module load bcftools/1.17
module load singularity
module load snpEff/4_3t
module load htslib/1.4

# Define input and output directories (edit to match your environment)
PROJECT="/path/to/project"
TOOLS="/path/to/tools"
REF_DIR="/path/to/reference"
REF="$REF_DIR/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
DBSNP_VCF="$REF_DIR/snpeff/00_All_chr.vcf.gz"
BED="$PROJECT/target_regions.bed"
FASTQ="$PROJECT/QC"
OUTPUT="$PROJECT/Output"
ALIGN="$PROJECT/BAM"
MINIMAP2="$TOOLS/minimap2-2.29_x64-linux/minimap2"
BCFTOOLS="$TOOLS/bcftools-1.23/bcftools"

# Basecalling modes and per-mode settings
# declare uses associative arrays to map basecalling modes to their respective tags, minimap2 presets, and bcftools platforms
MODES=(Fast HAC SUP)
declare -A TAG=( [Fast]=fast [HAC]=high [SUP]=super )
declare -A MM2_PRESET=( [Fast]=map-ont [HAC]=lr:hq [SUP]=lr:hq )
declare -A BCF_PLATFORM=( [Fast]=ont [HAC]=ont [SUP]=ont-sup )

# Parameters for Clair3
# Each run is "<basecalling mode>:<output subfolder>:<model>"
PLATFORM='ont'
CLAIR_RUNS=(
  "Fast:clair3:ont"
  "HAC:clair3:r1041_e82_400bps_hac_v500"
  "SUP:clair3:r1041_e82_400bps_sup_v500"
  "SUP:old_clair3:r1041_e82_400bps_sup_v410"   # SUP with the previous model
)
SIF_PATH="$TOOLS/clair3"
THREADS=48

# Add a tmp folder for Clair3
MY_TMP="$PROJECT/tmp_clair"
mkdir -p "$MY_TMP"
export TMPDIR="$MY_TMP"
export TEMP="$MY_TMP"
export TMP="$MY_TMP"

# Create output directories
for M in "${MODES[@]}"; do
  mkdir -p "$ALIGN/$M" "$OUTPUT/$M/stats" "$OUTPUT/$M/vcf/bcftools/stats"
done
for RUN in "${CLAIR_RUNS[@]}"; do
  IFS=: read -r M SUB MODEL <<< "$RUN"
  mkdir -p "$OUTPUT/$M/vcf/$SUB/stats"
done

#-------------#
### MAPPING ###
#-------------#

for M in "${MODES[@]}"; do
  T=${TAG[$M]}

  # Map with minimap2
  echo "$(date): [$M] Mapping with minimap2"
  $MINIMAP2 -t 48 -ax "${MM2_PRESET[$M]}" "$REF" "$FASTQ/$M/preprocess_${T}_fastq.gz" > "$ALIGN/$M/targeted_${T}.sam"

  # Convert SAM to BAM and sort
  echo "$(date): [$M] Converting SAM to BAM and sorting"
  samtools view -@ 24 -bS "$ALIGN/$M/targeted_${T}.sam" | samtools sort -@ 24 -o "$ALIGN/$M/targeted_${T}.bam"

  # Remove intermediate SAM file
  rm "$ALIGN/$M/targeted_${T}.sam"

  # Index BAM file
  echo "$(date): [$M] Indexing BAM file"
  samtools index -@ 48 "$ALIGN/$M/targeted_${T}.bam"
done

#----------------#
### STATISTICS ###
#----------------#

for M in "${MODES[@]}"; do
  T=${TAG[$M]}
  STATS="$OUTPUT/$M/stats"

  # Extract subset from bam file for the targeted region
  echo "$(date): [$M] Extracting subset from BAM file for targeted region"
  samtools view -@ 48 -b "$ALIGN/$M/targeted_${T}.bam" -L "$BED" > "$ALIGN/$M/target_${T}.bam"
  samtools index -@ 48 "$ALIGN/$M/target_${T}.bam"

  echo "$(date): [$M] Running samtools flagstat, idxstats and stats"
  samtools flagstat -@ 48 "$ALIGN/$M/target_${T}.bam" > "$STATS/flagstat.txt"
  samtools idxstats -@ 48 "$ALIGN/$M/target_${T}.bam" > "$STATS/idxstats.txt"
  samtools stats -@ 48 "$ALIGN/$M/target_${T}.bam" > "$STATS/stats.txt"
done

#---------------------#
### VARIANT CALLING ###
#---------------------#

# Call SNPs with bcftools using target BED file
echo "$(date): Calling SNPs with bcftools"
for M in "${MODES[@]}"; do
  T=${TAG[$M]}
  VCF_B="$OUTPUT/$M/vcf/bcftools"

  # Extract SNPs only
  $BCFTOOLS mpileup --threads 24 -f "$REF" -R "$BED" -X "${BCF_PLATFORM[$M]}" -a AD "$ALIGN/$M/targeted_${T}.bam" | \
    $BCFTOOLS call --threads 24 -mv -Oz -f GQ | \
    $BCFTOOLS view -v snps -Oz -o "$VCF_B/targeted_${T}_snps.vcf.gz"

  # Sort and index SNP VCF file
  bcftools sort -Oz -o "$VCF_B/targeted_${T}_snps_sorted.vcf.gz" "$VCF_B/targeted_${T}_snps.vcf.gz"
  tabix -p vcf "$VCF_B/targeted_${T}_snps_sorted.vcf.gz"

  # Add rsIDs to SNP VCF file and index it
  bcftools annotate -c ID -a "$DBSNP_VCF" "$VCF_B/targeted_${T}_snps_sorted.vcf.gz" -Oz -o "$VCF_B/targeted_${T}_snps.rs.vcf.gz"
  tabix -p vcf "$VCF_B/targeted_${T}_snps.rs.vcf.gz"
done

# Call variants with Clair3 using the targeted BED file
echo "$(date): Calling variants with Clair3"

# Download image only if not present
if [ ! -f "$SIF_PATH/clair3_latest.sif" ]; then
  singularity pull "$SIF_PATH/clair3_latest.sif" docker://hkubal/clair3:latest
fi

for RUN in "${CLAIR_RUNS[@]}"; do
  IFS=: read -r M SUB MODEL <<< "$RUN"
  T=${TAG[$M]}
  VCF_C="$OUTPUT/$M/vcf/$SUB"
  INPUT_DIR="$ALIGN/$M"

  echo "$(date): [$M/$SUB] Running Clair3 with model $MODEL"
  singularity exec \
    -B /usr/lib/locale/:/usr/lib/locale/,${INPUT_DIR}:${INPUT_DIR},${VCF_C}:${VCF_C},${REF_DIR}:${REF_DIR},${PROJECT}:${PROJECT},${MY_TMP}:${MY_TMP} \
    ${SIF_PATH}/clair3_latest.sif \
    /opt/bin/run_clair3.sh \
    --bam_fn="$INPUT_DIR/targeted_${T}.bam" \
    --ref_fn="$REF" \
    --bed_fn="$BED" \
    --threads="$THREADS" \
    --platform="$PLATFORM" \
    --model_path="/opt/models/$MODEL" \
    --output="${VCF_C}"

  # Extract SNPs from Clair3 VCF file and index it
  bcftools view -v snps "$VCF_C/merge_output.vcf.gz" -Oz -o "$VCF_C/merge_output_snps.vcf.gz"
  tabix -p vcf "$VCF_C/merge_output_snps.vcf.gz"

  # Add rsIDs to Clair3 SNP file and index it
  bcftools annotate -c ID -a "$DBSNP_VCF" "$VCF_C/merge_output_snps.vcf.gz" -Oz -o "$VCF_C/clair3_snps.rs.vcf.gz"
  tabix -p vcf "$VCF_C/clair3_snps.rs.vcf.gz"
done

#--------------------------------#
### FILTERING AND PLOTTING VCF ###
#--------------------------------#

echo "$(date): Filtering SNP VCF files and generating SNP statistics"

# bcftools: QUAL>20 && DP>5
for M in "${MODES[@]}"; do
  T=${TAG[$M]}
  VCF_B="$OUTPUT/$M/vcf/bcftools"

  bcftools filter -i 'QUAL>20 && DP>5' -Oz -o "$VCF_B/filtered_targeted_${T}_snps.rs.vcf.gz" "$VCF_B/targeted_${T}_snps.rs.vcf.gz"
  tabix -p vcf "$VCF_B/filtered_targeted_${T}_snps.rs.vcf.gz"

  # Unfiltered and filtered SNP stats
  bcftools stats "$VCF_B/targeted_${T}_snps.rs.vcf.gz" > "$VCF_B/stats/targeted_${T}_snps.stats"
  bcftools stats "$VCF_B/filtered_targeted_${T}_snps.rs.vcf.gz" > "$VCF_B/stats/filtered_targeted_${T}_snps.stats"
done

# Clair3: QUAL>5 && DP>5
for RUN in "${CLAIR_RUNS[@]}"; do
  IFS=: read -r M SUB MODEL <<< "$RUN"
  VCF_C="$OUTPUT/$M/vcf/$SUB"

  bcftools filter -i 'QUAL>5 && DP>5' -Oz -o "$VCF_C/filtered_clair3_snps.rs.vcf.gz" "$VCF_C/clair3_snps.rs.vcf.gz"
  tabix -p vcf "$VCF_C/filtered_clair3_snps.rs.vcf.gz"

  # Unfiltered and filtered SNP stats
  bcftools stats "$VCF_C/clair3_snps.rs.vcf.gz" > "$VCF_C/stats/clair3_snps.rs.vcf.stats"
  bcftools stats "$VCF_C/filtered_clair3_snps.rs.vcf.gz" > "$VCF_C/stats/filtered_clair3_snps.rs.vcf.stats"
done

#-------------------#
### CLEANING STEP ###
#-------------------#

echo "$(date): Cleaning temporary files and directories"

for M in "${MODES[@]}"; do
  T=${TAG[$M]}
  VCF_B="$OUTPUT/$M/vcf/bcftools"

  # Remove preprocess fastq file
  rm -f "$FASTQ/$M/preprocess_${T}_fastq.gz"

  # Remove intermediate SNP VCF files (bcftools): unsorted and sorted (before annotation)
  rm -f "$VCF_B/targeted_${T}_snps.vcf.gz"{,.tbi} "$VCF_B/targeted_${T}_snps_sorted.vcf.gz"{,.tbi}
done

for RUN in "${CLAIR_RUNS[@]}"; do
  IFS=: read -r M SUB MODEL <<< "$RUN"
  VCF_C="$OUTPUT/$M/vcf/$SUB"

  # Remove all-variants merge_output files and SNP files before annotation (keeping only annotated SNPs),
  # then the remaining Clair3 intermediate files
  rm -f "$VCF_C/merge_output.vcf.gz"{,.tbi} "$VCF_C/merge_output_snps.vcf.gz"{,.tbi}
  rm -f "$VCF_C/full_alignment.vcf.gz"{,.tbi} "$VCF_C/pileup.vcf.gz"{,.tbi} "$VCF_C/run_clair3.log"
  rm -rf "$VCF_C/log" "$VCF_C/tmp"
done

# Clean up temporary directory
rm -rf "$MY_TMP"

echo "$(date): Pipeline completed successfully"
