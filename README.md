# ONT targeted variant calling: basecalling-mode comparison

Refactored MSc Thesis Bash/Python pipeline to call and compare small variants (SNPs) in a targeted
region sequenced with Oxford Nanopore. It evaluates three basecalling modes
(**Fast**, **HAC**, **SUP**) using two SNP callers (**bcftools**, **Clair3**),
providing a foundation for benchmarking both the callers and ONT basecalling
algorithms.

## Repository layout

```
pipeline/    Genome analysis pipeline (SLURM-ready)
  00_preprocess.sh    FASTQ trimming/filtering (fastplong)
  01_pipeline.sh      Mapping (minimap2), BAM stats, SNP calling (bcftools, Clair3), filtering
  02_annotation.sh    snpEff + ClinVar annotation, SV calling (Sniffles) + AnnotSV
  03_phasing.sh       Phasing and haplotagging (WhatsHap), BAM split by haplotype
  run_*.sh            SLURM launchers, one per step

analysis/    Downstream comparison of the call sets
  00_curate_variants.sh    Strip VCF headers
  01_extract_vcf.py        VCF -> TSV (CHROM, POS, ID, REF, ALT, QUAL, DP, AF, GT, ...)
  02_compare_variants.py   bcftools vs Clair3 within each basecalling mode
  03_unique.py             Split unique variants by rsID presence, query ClinVar (Entrez)
  04_compare_overlap.py    Fast vs SUP and HAC vs SUP, per caller, with rsID statistics
  05_comparison_clair.sh   Old vs new Clair3 model (bcftools isec)
```

## Requirements

samtools, bcftools, htslib, minimap2, fastplong, Clair3 (Singularity), snpEff/SnpSift,
Sniffles2, AnnotSV, WhatsHap (Singularity), Python 3 with pandas and Biopython.

## Usage

1. Edit the path variables at the top of each script (`PROJECT`, `TOOLS`, `REF_DIR`, ...).
   All paths are placeholders (`/path/to/...`).
2. Put the targeted region(s) in `$PROJECT/target_regions.bed`.
3. Create a `logs/` folder, then submit in order: `sbatch run_preprocess.sh`, `run_pipeline.sh`,
   `run_annotation.sh`, `run_phasing.sh`.
4. Run the `analysis/` scripts in numeric order.

The basecalling modes are defined once at the top of each pipeline script (`MODES`, `TAG`, and the
per-mode settings arrays), and the steps loop over them.
