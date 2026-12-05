import pandas as pd
import os

# Define the path to the TSV files
tsv_folder = "/path/to/project/Analysis/01_Extracted_Variants"
tsv_fast = f"{tsv_folder}/Fast"
tsv_hac = f"{tsv_folder}/HAC"
tsv_sup = f"{tsv_folder}/SUP"
tsv_output = "/path/to/project/Analysis/02_Comparison"
tsv_output_fast = f"{tsv_output}/Fast"
tsv_output_hac = f"{tsv_output}/HAC"
tsv_output_sup = f"{tsv_output}/SUP"

# Define the TSV files for each tool
tsv_bcftools_fast = f"{tsv_fast}/bcftools_variants.tsv"
tsv_bcftools_hac = f"{tsv_hac}/bcftools_variants.tsv"
tsv_bcftools_sup = f"{tsv_sup}/bcftools_variants.tsv"
tsv_clair_fast = f"{tsv_fast}/clair3_variants.tsv"
tsv_clair_hac = f"{tsv_hac}/clair3_variants.tsv"
tsv_clair_sup = f"{tsv_sup}/clair3_variants.tsv"

# Make output directories if they don't exist
os.makedirs(tsv_output_fast, exist_ok=True)
os.makedirs(tsv_output_hac, exist_ok=True)
os.makedirs(tsv_output_sup, exist_ok=True)

# Define the key columns for merging
key_cols = ['CHROM', 'POS', 'REF', 'ALT']

# Function to read TSV files into DataFrames
def read_tsv(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"File not found: {path}")
    df = pd.read_csv(path, sep='\t')
    return df

# Function to perform comparison between bcftools and clair3
def compare_variants(bcftools_file, clair_file, output_dir, mode_name):
    print(f"\n=== Comparing {mode_name} basecalling variants ===")
    
    # Read the TSV files
    df_bcftools = read_tsv(bcftools_file)
    df_clair = read_tsv(clair_file)
    
    print(f"{mode_name} bcftools variants: {len(df_bcftools)}")
    print(f"{mode_name} clair3 variants: {len(df_clair)}")
    
    # Get common rows between bcftools and clair3
    """Main comparison logic"""
    common_bcf_clair = pd.merge(
        df_bcftools,
        df_clair,
        how='inner',
        on=key_cols,
        suffixes=('_bcftools', '_clair3')
    )

    # Remove duplicated ID from clair3 and reorder columns
    if 'ID_clair3' in common_bcf_clair.columns:
        common_bcf_clair = common_bcf_clair.drop(columns=['ID_clair3'])

    # Prefer ID from bcftools if present and rename it to generic ID
    if 'ID_bcftools' in common_bcf_clair.columns:
        common_bcf_clair = common_bcf_clair.rename(columns={'ID_bcftools': 'ID'})

    # Build desired column order: CHROM, POS, ID, REF, ALT, then the remaining columns
    first_cols = ['CHROM', 'POS']
    if 'ID' in common_bcf_clair.columns:
        first_cols.append('ID')
    first_cols.extend(['REF', 'ALT'])

    # Keep all other columns in their existing relative order
    remaining_cols = [c for c in common_bcf_clair.columns if c not in first_cols]
    common_bcf_clair = common_bcf_clair[first_cols + remaining_cols]
    
    # Get unique variants for each tool
    # Unique to bcftools (not found in clair3) - keep only original bcftools columns
    bcf_in_clair = df_bcftools.merge(df_clair[key_cols], how='left', on=key_cols, indicator=True)
    unique_bcf_vs_clair = df_bcftools[bcf_in_clair['_merge'] == 'left_only']
    
    # Unique to clair3 (not found in bcftools) - keep only original clair3 columns
    clair_in_bcf = df_clair.merge(df_bcftools[key_cols], how='left', on=key_cols, indicator=True)
    unique_clair_vs_bcf = df_clair[clair_in_bcf['_merge'] == 'left_only']
    
    # Save the unique and common rows to files
    common_bcf_clair.to_csv(f"{output_dir}/common_bcftools_clair3.tsv", sep='\t', index=False)
    unique_bcf_vs_clair.to_csv(f"{output_dir}/unique_bcftools.tsv", sep='\t', index=False)
    unique_clair_vs_bcf.to_csv(f"{output_dir}/unique_clair3.tsv", sep='\t', index=False)
    
    # Save the number of rows in each DataFrame
    with open(f"{output_dir}/variant_counts.txt", "w") as f:
        f.write(f"=== {mode_name} Basecalling Comparison ===\n")
        f.write(f"Number of variants found with bcftools: {len(df_bcftools)}\n")
        f.write(f"Number of variants found with clair3: {len(df_clair)}\n")
        f.write(f"Number of unique variants in bcftools (not in clair3): {len(unique_bcf_vs_clair)}\n")
        f.write(f"Number of unique variants in clair3 (not in bcftools): {len(unique_clair_vs_bcf)}\n")
        f.write(f"Number of common variants between bcftools and clair3: {len(common_bcf_clair)}\n")
        
        # Calculate overlap percentage relative to the total number of variants
        total_variants = len(df_bcftools) + len(df_clair) - len(common_bcf_clair)
        overlap_pct = len(common_bcf_clair) / total_variants * 100 if total_variants > 0 else 0
        f.write(f"Overlap percentage (common/total): {overlap_pct:.2f}%\n")
        
        # Overlap relative to each caller
        overlap_pct_bcf = len(common_bcf_clair) / len(df_bcftools) * 100 if len(df_bcftools) > 0 else 0
        overlap_pct_clair = len(common_bcf_clair) / len(df_clair) * 100 if len(df_clair) > 0 else 0
        f.write(f"Overlap vs bcftools: {overlap_pct_bcf:.2f}%\n")
        f.write(f"Overlap vs clair3: {overlap_pct_clair:.2f}%\n")
    
    print(f"{mode_name} comparison completed. Results saved to {output_dir}")
    return len(df_bcftools), len(df_clair), len(common_bcf_clair), len(unique_bcf_vs_clair), len(unique_clair_vs_bcf)

# Perform comparisons for all three basecalling modes
print("Starting variant comparisons for all basecalling modes...")

# Fast basecalling comparison
fast_results = compare_variants(tsv_bcftools_fast, tsv_clair_fast, tsv_output_fast, "Fast")

# HAC basecalling comparison
hac_results = compare_variants(tsv_bcftools_hac, tsv_clair_hac, tsv_output_hac, "HAC")

# SUP basecalling comparison
sup_results = compare_variants(tsv_bcftools_sup, tsv_clair_sup, tsv_output_sup, "SUP")

# Create a summary comparison across all modes
summary_file = f"{tsv_output}/summary_all_modes.csv"
with open(summary_file, "w") as f:

    modes = ["Fast", "HAC", "SUP"]
    results = [fast_results, hac_results, sup_results]
    
    f.write("Mode,Bcftools,Clair3,Total,Common,Overlap_Common_in_Total_%,Unique_Bcftools,Unique_Clair3,Bcftools_in_Common_%,Clair3_in_Common_%\n")
    for mode, (bcf, clair, common, unique_bcf, unique_clair) in zip(modes, results):
        total_variants = bcf + clair - common
        overlap_pct_total = common / total_variants * 100 if total_variants > 0 else 0
        bcftools_in_common_pct = common / bcf * 100 if bcf > 0 else 0
        clair3_in_common_pct = common / clair * 100 if clair > 0 else 0
        f.write(f"{mode},{bcf},{clair},{total_variants},{common},{overlap_pct_total:.2f},{unique_bcf},{unique_clair},{bcftools_in_common_pct:.2f},{clair3_in_common_pct:.2f}\n")



print(f"\nAll comparisons completed!")
print(f"Summary saved to: {summary_file}")