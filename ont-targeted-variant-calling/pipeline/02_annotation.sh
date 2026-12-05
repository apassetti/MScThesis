#!/bin/bash
set -euo pipefail

# Load necessary modules
module load bcftools/1.17
module load snpEff/4_3t
module load htslib/1.4
module load bedtools/2.27.1

# Define input and output directories (edit to match your environment)
PROJECT="/path/to/project"
TOOLS="/path/to/tools"
REF_DIR="/path/to/reference"
REF="$REF_DIR/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
OUTPUT="$PROJECT/Output"
ALIGN="$PROJECT/BAM"
BED="$PROJECT/target_regions.bed"
ENV="/path/to/envs"
ANNOTSV="$TOOLS/AnnotSV/bin/AnnotSV"

# Basecalling modes and the tag used in the file names
MODES=(Fast HAC SUP)
declare -A TAG=( [Fast]=fast [HAC]=high [SUP]=super )

# SNP callsets to annotate, each as
# "<mode>|<filtered input VCF>|<snpEff output prefix>|<ClinVar output prefix>"
CALLSETS=()
for M in "${MODES[@]}"; do
  T=${TAG[$M]}
  CALLSETS+=("$M|$OUTPUT/$M/vcf/bcftools/filtered_targeted_${T}_snps.rs.vcf.gz|targeted_snps_${T}|bcftools.snps")
  CALLSETS+=("$M|$OUTPUT/$M/vcf/clair3/filtered_clair3_snps.rs.vcf.gz|clair3_snps_${T}|clair3.snps")
done
CALLSETS+=("SUP|$OUTPUT/SUP/vcf/old_clair3/filtered_clair3_snps.rs.vcf.gz|old_clair3_snps|old_clair3.snps")

# Create the output directories if they don't exist
for M in "${MODES[@]}"; do
  mkdir -p "$OUTPUT/$M/snpEff/stats" "$OUTPUT/$M/sniffles/stats"
done

#---------------------#
### SNP ANNOTATION  ###
#---------------------#

for CALLSET in "${CALLSETS[@]}"; do
  IFS='|' read -r M INPUT_VCF PREFIX CLINVAR_PREFIX <<< "$CALLSET"
  SNPEFF="$OUTPUT/$M/snpEff"

  # Annotate SNP VCF file with snpEff
  echo "Annotating $PREFIX with snpEff"
  java -Xmx128g -jar ${SNPEFF_JAR} -dataDir $REF_DIR/snpeff -stats $SNPEFF/stats/$PREFIX.html -csvStats $SNPEFF/stats/$PREFIX.csv GRCh38.86 $INPUT_VCF | bgzip > $SNPEFF/$PREFIX.annotated.vcf.gz
  tabix -p vcf $SNPEFF/$PREFIX.annotated.vcf.gz

  # Add ClinVar annotations to SNP file
  echo "Adding ClinVar annotations to $PREFIX"
  java -Xmx128g -jar ${SNPSIFT_JAR} annotate $REF_DIR/snpeff/clinvar.vcf.gz $SNPEFF/$PREFIX.annotated.vcf.gz | bgzip > $SNPEFF/$CLINVAR_PREFIX.clinvar.annotated.vcf.gz
  tabix -p vcf $SNPEFF/$CLINVAR_PREFIX.clinvar.annotated.vcf.gz

  # Remove intermediate annotated files
  rm -rf $SNPEFF/$PREFIX.annotated.vcf.gz $SNPEFF/$PREFIX.annotated.vcf.gz.tbi
done

#--------------------------------#
### STRUCTURAL VARIANT CALLING ###
#--------------------------------#

# Calling structural variants with Sniffles
echo "Calling structural variants with Sniffles"
source $ENV/sniffles2-env/bin/activate

for M in "${MODES[@]}"; do
  T=${TAG[$M]}
  SNIFFLES="$OUTPUT/$M/sniffles"

  sniffles --reference $REF -i $ALIGN/$M/targeted_${T}.bam -v $SNIFFLES/sniffles.vcf.gz --threads 48
done

deactivate

for M in "${MODES[@]}"; do
  SNIFFLES="$OUTPUT/$M/sniffles"

  # Filter sniffles output
  bcftools view -R $BED -Oz -o $SNIFFLES/sniffles.filtered.vcf.gz $SNIFFLES/sniffles.vcf.gz
  tabix -p vcf $SNIFFLES/sniffles.filtered.vcf.gz

  # Annotate Sniffles VCF file with AnnotSV
  echo "Annotating $M Sniffles VCF with AnnotSV"
  $ANNOTSV -SVinputFile $SNIFFLES/sniffles.filtered.vcf.gz -genomeBuild GRCh38 -outputDir $SNIFFLES/annotsv_output

  # Get statistics on the Sniffles VCF file
  bcftools stats $SNIFFLES/sniffles.filtered.vcf.gz > $SNIFFLES/stats/sniffles.stats

  # Remove Sniffles intermediate files
  rm -rf $SNIFFLES/sniffles.vcf.gz $SNIFFLES/sniffles.vcf.gz.tbi
done

echo "Annotation completed successfully"
