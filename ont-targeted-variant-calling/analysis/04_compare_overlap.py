import pandas as pd
import os

# Define the path to the TSV files
tsv_folder = "/path/to/project/Analysis/01_Extracted_Variants"
tsv_fast = f"{tsv_folder}/Fast"
tsv_hac = f"{tsv_folder}/HAC"
tsv_sup = f"{tsv_folder}/SUP"
tsv_output = "/path/to/project/Analysis/04_Overlap"

# Define output directories for different comparisons
tsv_output_fast_sup = f"{tsv_output}/Fast_SUP"
tsv_output_hac_sup = f"{tsv_output}/HAC_SUP"

# Define the TSV files for each tool and chemistry
tsv_bcftools_fast = f"{tsv_fast}/bcftools_variants.tsv"
tsv_bcftools_hac = f"{tsv_hac}/bcftools_variants.tsv"
tsv_bcftools_sup = f"{tsv_sup}/bcftools_variants.tsv"
tsv_clair_fast = f"{tsv_fast}/clair3_variants.tsv"
tsv_clair_hac = f"{tsv_hac}/clair3_variants.tsv"
tsv_clair_sup = f"{tsv_sup}/clair3_variants.tsv"

# Make output directories if they don't exist
os.makedirs(tsv_output_fast_sup, exist_ok=True)
os.makedirs(tsv_output_hac_sup, exist_ok=True)

# Define the key columns for merging
key_cols = ['CHROM', 'POS', 'REF', 'ALT']

# Function to read TSV files into DataFrames
def read_tsv(path):
    if not os.path.exists(path):
        raise FileNotFoundError(f"File not found: {path}")
    df = pd.read_csv(path, sep='\t')
    return df

# Function to analyze rsID presence in a dataframe
def analyze_rsid(df, id_column='ID'):
    """
    Analyze rsID presence in the ID column of a dataframe
    Returns: (total_variants, variants_with_rsid, variants_without_rsid, rsid_percentage)
    """
    total_variants = len(df)
    if total_variants == 0:
        return 0, 0, 0, 0.0
    
    # Check if ID column exists
    if id_column not in df.columns:
        print(f"Warning: {id_column} column not found in dataframe")
        print(f"Available columns: {df.columns.tolist()}")
        return total_variants, 0, total_variants, 0.0
    
    # Count variants with rsID (not equal to ".")
    variants_with_rsid = len(df[df[id_column] != '.'])
    variants_without_rsid = len(df[df[id_column] == '.'])
    rsid_percentage = (variants_with_rsid / total_variants) * 100
    
    return total_variants, variants_with_rsid, variants_without_rsid, rsid_percentage

# Function to perform comparison between two basecalling chemistries for the same caller
def compare_caller_chemistries(chem1_file, chem2_file, output_dir, caller_name, chem1_name, chem2_name):
    print(f"\n=== Comparing {caller_name} between {chem1_name} and {chem2_name} basecalling ===")
    
    # Read the TSV files
    df_chem1 = read_tsv(chem1_file)
    df_chem2 = read_tsv(chem2_file)
    # Preserve original column order for later cleanup of unique sets
    chem1_cols = df_chem1.columns.tolist()
    chem2_cols = df_chem2.columns.tolist()
    
    # Debug: Print column names and counts
    print(f"{caller_name} {chem1_name} columns:", df_chem1.columns.tolist())
    print(f"{caller_name} {chem2_name} columns:", df_chem2.columns.tolist())
    print(f"{caller_name} {chem1_name} variants: {len(df_chem1)}")
    print(f"{caller_name} {chem2_name} variants: {len(df_chem2)}")
    
    # Find variants common to both chemistries
    common_variants = df_chem1.merge(df_chem2, how='inner', on=key_cols, suffixes=(f'_{chem1_name.lower()}', f'_{chem2_name.lower()}'))
    
    # Find variants unique to each chemistry
    # Unique to first chemistry (not in second)
    unique_chem1 = df_chem1.merge(
        df_chem2[key_cols],
        how='left',
        on=key_cols,
        indicator='_merge'
    )
    unique_chem1 = unique_chem1[unique_chem1['_merge'] == 'left_only'].drop('_merge', axis=1)
    # Keep only original columns from chem1 to avoid duplicated suffixed columns
    unique_chem1 = unique_chem1[chem1_cols]
    
    # Unique to second chemistry (not in first)
    unique_chem2 = df_chem2.merge(
        df_chem1[key_cols],
        how='left',
        on=key_cols,
        indicator='_merge'
    )
    unique_chem2 = unique_chem2[unique_chem2['_merge'] == 'left_only'].drop('_merge', axis=1)
    # Keep only original columns from chem2
    unique_chem2 = unique_chem2[chem2_cols]
    
    intersection_size = len(common_variants)
    
    # Save results to files
    common_variants.to_csv(f"{output_dir}/common_{chem1_name.lower()}_{chem2_name.lower()}.tsv", sep='\t', index=False)
    unique_chem1.to_csv(f"{output_dir}/unique_{chem1_name.lower()}.tsv", sep='\t', index=False)
    unique_chem2.to_csv(f"{output_dir}/unique_{chem2_name.lower()}.tsv", sep='\t', index=False)
    
    # Save summary statistics
    with open(f"{output_dir}/{chem1_name.lower()}_{chem2_name.lower()}_comparison_counts.txt", "w") as f:
        f.write(f"=== {caller_name} {chem1_name} vs {chem2_name} Comparison ===\n")
        f.write(f"Number of variants found with {chem1_name}: {len(df_chem1)}\n")
        f.write(f"Number of variants found with {chem2_name}: {len(df_chem2)}\n")
        f.write(f"Number of unique variants in {chem1_name} (not in {chem2_name}): {len(unique_chem1)}\n")
        f.write(f"Number of unique variants in {chem2_name} (not in {chem1_name}): {len(unique_chem2)}\n")

        # Calculate total distinct variants across both chemistries before reporting common
        total_variants = len(df_chem1) + len(df_chem2) - intersection_size
        f.write(f"Total number of distinct variants across {chem1_name} and {chem2_name}: {total_variants}\n")
        f.write(f"Number of common variants between {chem1_name} and {chem2_name}: {intersection_size}\n")
        
        # Calculate overlap percentages
        overlap_pct = intersection_size / total_variants * 100 if total_variants > 0 else 0
        f.write(f"Overlap percentage (common/total): {overlap_pct:.2f}%\n")
        
        # Overlap relative to each chemistry
        overlap_pct_chem1 = intersection_size / len(df_chem1) * 100 if len(df_chem1) > 0 else 0
        overlap_pct_chem2 = intersection_size / len(df_chem2) * 100 if len(df_chem2) > 0 else 0
        f.write(f"Overlap vs {chem1_name}: {overlap_pct_chem1:.2f}%\n")
        f.write(f"Overlap vs {chem2_name}: {overlap_pct_chem2:.2f}%\n")
        
        # Analyze rsID presence
        f.write(f"\n=== rsID Analysis ===\n")
        
        # rsID analysis for chem1
        total1, with_rsid1, without_rsid1, rsid_pct1 = analyze_rsid(df_chem1)
        f.write(f"{chem1_name} - Total variants: {total1}, With rsID: {with_rsid1}, Without rsID: {without_rsid1}, rsID percentage: {rsid_pct1:.2f}%\n")
        
        # rsID analysis for chem2
        total2, with_rsid2, without_rsid2, rsid_pct2 = analyze_rsid(df_chem2)
        f.write(f"{chem2_name} - Total variants: {total2}, With rsID: {with_rsid2}, Without rsID: {without_rsid2}, rsID percentage: {rsid_pct2:.2f}%\n")
        
        # rsID analysis for common variants (use first chemistry's ID column)
        id_col_common = f"ID_{chem1_name.lower()}"
        if id_col_common not in common_variants.columns:
            id_col_common = 'ID'  # fallback to original column name
        total_common, with_rsid_common, without_rsid_common, rsid_pct_common = analyze_rsid(common_variants, id_col_common)
        f.write(f"Common - Total variants: {total_common}, With rsID: {with_rsid_common}, Without rsID: {without_rsid_common}, rsID percentage: {rsid_pct_common:.2f}%\n")
        
        # rsID analysis for unique variants
        # For unique variants, we need to check which ID column exists after the merge
        # The merge with indicator adds suffixes, so we need to find the right column
        id_col_unique1 = 'ID'
        if 'ID' not in unique_chem1.columns and f'ID_{chem1_name.lower()}' in unique_chem1.columns:
            id_col_unique1 = f'ID_{chem1_name.lower()}'
        total_unique1, with_rsid_unique1, without_rsid_unique1, rsid_pct_unique1 = analyze_rsid(unique_chem1, id_col_unique1)
        f.write(f"Unique {chem1_name} - Total variants: {total_unique1}, With rsID: {with_rsid_unique1}, Without rsID: {without_rsid_unique1}, rsID percentage: {rsid_pct_unique1:.2f}%\n")
        
        id_col_unique2 = 'ID'
        if 'ID' not in unique_chem2.columns and f'ID_{chem2_name.lower()}' in unique_chem2.columns:
            id_col_unique2 = f'ID_{chem2_name.lower()}'
        total_unique2, with_rsid_unique2, without_rsid_unique2, rsid_pct_unique2 = analyze_rsid(unique_chem2, id_col_unique2)
        f.write(f"Unique {chem2_name} - Total variants: {total_unique2}, With rsID: {with_rsid_unique2}, Without rsID: {without_rsid_unique2}, rsID percentage: {rsid_pct_unique2:.2f}%\n")
    
    print(f"{caller_name} {chem1_name} vs {chem2_name} comparison completed. Results saved to {output_dir}")
    return (len(df_chem1), len(df_chem2), intersection_size, len(unique_chem1), len(unique_chem2),
            overlap_pct_chem1, overlap_pct_chem2, overlap_pct,
            rsid_pct1, rsid_pct2, rsid_pct_common, rsid_pct_unique1, rsid_pct_unique2)

# Perform comparisons for each caller between different basecalling chemistries
print("Starting variant comparisons between different basecalling chemistries...")

# Fast vs SUP comparisons
print("\n" + "="*60)
print("FAST vs SUP COMPARISONS")
print("="*60)

# Create subdirectories for each caller within Fast_SUP
bcftools_fast_sup_dir = f"{tsv_output_fast_sup}/bcftools"
clair3_fast_sup_dir = f"{tsv_output_fast_sup}/clair3"
os.makedirs(bcftools_fast_sup_dir, exist_ok=True)
os.makedirs(clair3_fast_sup_dir, exist_ok=True)

# BCFtools comparison between Fast and SUP
bcftools_fast_sup_results = compare_caller_chemistries(
    tsv_bcftools_fast, tsv_bcftools_sup, 
    bcftools_fast_sup_dir, "BCFtools", "Fast", "SUP"
)

# Clair3 comparison between Fast and SUP
clair3_fast_sup_results = compare_caller_chemistries(
    tsv_clair_fast, tsv_clair_sup, 
    clair3_fast_sup_dir, "Clair3", "Fast", "SUP"
)

# HAC vs SUP comparisons
print("\n" + "="*60)
print("HAC vs SUP COMPARISONS")
print("="*60)

# Create subdirectories for each caller within HAC_SUP
bcftools_hac_sup_dir = f"{tsv_output_hac_sup}/bcftools"
clair3_hac_sup_dir = f"{tsv_output_hac_sup}/clair3"
os.makedirs(bcftools_hac_sup_dir, exist_ok=True)
os.makedirs(clair3_hac_sup_dir, exist_ok=True)

# BCFtools comparison between HAC and SUP
bcftools_hac_sup_results = compare_caller_chemistries(
    tsv_bcftools_hac, tsv_bcftools_sup, 
    bcftools_hac_sup_dir, "BCFtools", "HAC", "SUP"
)

# Clair3 comparison between HAC and SUP
clair3_hac_sup_results = compare_caller_chemistries(
    tsv_clair_hac, tsv_clair_sup, 
    clair3_hac_sup_dir, "Clair3", "HAC", "SUP"
)

# Create comprehensive summary for all comparisons
print("\n" + "="*60)
print("CREATING COMPREHENSIVE SUMMARY")
print("="*60)

# Fast vs SUP summary - OVERLAP TABLE
summary_fast_sup_file = f"{tsv_output_fast_sup}/summary_fast_sup_comparison.tsv"
with open(summary_fast_sup_file, "w") as f:
    f.write("=== Summary Fast vs SUP Comparison for Both Callers ===\n\n")
    f.write("Description:\n")
    f.write("  Fast: Number of variants called with Fast basecalling for the caller.\n")
    f.write("  SUP: Number of variants called with SUP basecalling for the caller.\n")
    f.write("  Common: Variants present in both basecalling chemistries (intersection).\n")
    f.write("  Unique_Fast / Unique_SUP: Variants present only in that basecalling chemistry (set difference).\n")
    f.write("  Overlap_Total_%: (Common / Total distinct variants across both chemistries) * 100.\n")
    f.write("  Overlap_Fast_% / Overlap_SUP_%: (Common / Count_<Chemistry>) * 100 (retention from each chemistry).\n\n")
    
    callers = ["BCFtools", "Clair3"]
    results = [bcftools_fast_sup_results, clair3_fast_sup_results]
    
    f.write("Caller\tFast\tSUP\tCommon\tUnique_Fast\tUnique_SUP\tOverlap_Total_%\tOverlap_Fast_%\tOverlap_SUP_%\n")
    for caller, (fast, sup, common, unique_fast, unique_sup, overlap_fast_pct, overlap_sup_pct, overlap_total_pct, rsid_fast, rsid_sup, rsid_common, rsid_unique_fast, rsid_unique_sup) in zip(callers, results):
        f.write(f"{caller}\t{fast}\t{sup}\t{common}\t{unique_fast}\t{unique_sup}\t{overlap_total_pct:.2f}\t{overlap_fast_pct:.2f}\t{overlap_sup_pct:.2f}\n")

# Fast vs SUP summary - rsID TABLE
summary_fast_sup_rsid_file = f"{tsv_output_fast_sup}/summary_fast_sup_rsid.tsv"
with open(summary_fast_sup_rsid_file, "w") as f:
    f.write("=== Summary Fast vs SUP rsID Analysis for Both Callers ===\n\n")
    f.write("Description:\n")
    f.write("  Fast_rsID_% / SUP_rsID_%: Percentage of Fast/SUP variants annotated with an rsID (ID column not '.').\n")
    f.write("  Unique_Fast_rsID_% / Unique_SUP_rsID_%: rsID percentage among variants unique to each chemistry.\n")
    f.write("  Common_rsID_%: rsID percentage among variants shared by both chemistries.\n\n")
    
    callers = ["BCFtools", "Clair3"]
    results = [bcftools_fast_sup_results, clair3_fast_sup_results]
    
    f.write("Caller\tFast_rsID_%\tSUP_rsID_%\tCommon_rsID_%\tUnique_Fast_rsID_%\tUnique_SUP_rsID_%\n")
    for caller, (fast, sup, common, unique_fast, unique_sup, overlap_fast_pct, overlap_sup_pct, overlap_total_pct, rsid_fast, rsid_sup, rsid_common, rsid_unique_fast, rsid_unique_sup) in zip(callers, results):
        f.write(f"{caller}\t{rsid_fast:.2f}\t{rsid_sup:.2f}\t{rsid_common:.2f}\t{rsid_unique_fast:.2f}\t{rsid_unique_sup:.2f}\n")

# HAC vs SUP summary - OVERLAP TABLE
summary_hac_sup_file = f"{tsv_output_hac_sup}/summary_hac_sup_comparison.tsv"
with open(summary_hac_sup_file, "w") as f:
    f.write("=== Summary HAC vs SUP Comparison for Both Callers ===\n\n")
    f.write("Description:\n")
    f.write("  HAC: Number of variants called with HAC basecalling for the caller.\n")
    f.write("  SUP: Number of variants called with SUP basecalling for the caller.\n")
    f.write("  Common: Variants present in both basecalling chemistries (intersection).\n")
    f.write("  Unique_HAC / Unique_SUP: Variants present only in that basecalling chemistry (set difference).\n")
    f.write("  Overlap_Total_%: (Common / Total distinct variants across both chemistries) * 100.\n")
    f.write("  Overlap_HAC_% / Overlap_SUP_%: (Common / Count_<Chemistry>) * 100 (retention from each chemistry).\n\n")
    
    callers = ["BCFtools", "Clair3"]
    results = [bcftools_hac_sup_results, clair3_hac_sup_results]
    
    f.write("Caller\tHAC\tSUP\tCommon\tUnique_HAC\tUnique_SUP\tOverlap_Total_%\tOverlap_HAC_%\tOverlap_SUP_%\n")
    for caller, (hac, sup, common, unique_hac, unique_sup, overlap_hac_pct, overlap_sup_pct, overlap_total_pct, rsid_hac, rsid_sup, rsid_common, rsid_unique_hac, rsid_unique_sup) in zip(callers, results):
        f.write(f"{caller}\t{hac}\t{sup}\t{common}\t{unique_hac}\t{unique_sup}\t{overlap_total_pct:.2f}\t{overlap_hac_pct:.2f}\t{overlap_sup_pct:.2f}\n")

# HAC vs SUP summary - rsID TABLE
summary_hac_sup_rsid_file = f"{tsv_output_hac_sup}/summary_hac_sup_rsid.tsv"
with open(summary_hac_sup_rsid_file, "w") as f:
    f.write("=== Summary HAC vs SUP rsID Analysis for Both Callers ===\n\n")
    f.write("Description:\n")
    f.write("  HAC_rsID_% / SUP_rsID_%: Percentage of HAC/SUP variants annotated with an rsID (ID column not '.').\n")
    f.write("  Unique_HAC_rsID_% / Unique_SUP_rsID_%: rsID percentage among variants unique to each chemistry.\n")
    f.write("  Common_rsID_%: rsID percentage among variants shared by both chemistries.\n\n")
    
    callers = ["BCFtools", "Clair3"]
    results = [bcftools_hac_sup_results, clair3_hac_sup_results]
    
    f.write("Caller\tHAC_rsID_%\tSUP_rsID_%\tCommon_rsID_%\tUnique_HAC_rsID_%\tUnique_SUP_rsID_%\n")
    for caller, (hac, sup, common, unique_hac, unique_sup, overlap_hac_pct, overlap_sup_pct, overlap_total_pct, rsid_hac, rsid_sup, rsid_common, rsid_unique_hac, rsid_unique_sup) in zip(callers, results):
        f.write(f"{caller}\t{rsid_hac:.2f}\t{rsid_sup:.2f}\t{rsid_common:.2f}\t{rsid_unique_hac:.2f}\t{rsid_unique_sup:.2f}\n")

# Split overall summaries into four separate files

# Make a readme file explaining the summary files
readme_file = f"{tsv_output}/README_summary_files.txt"
with open(readme_file, "w") as f:
    f.write("=== README for Summary Files ===\n\n")
    f.write("=== Fast vs SUP Overall Comparison (Both Callers) ===\n")
    f.write("Description:\n")
    f.write("  Count_Fast / Count_SUP: Number of variants for each chemistry.\n")
    f.write("  Common: Variants present in both chemistries.\n")
    f.write("  Unique_Fast / Unique_SUP: Variants exclusive to a chemistry.\n")
    f.write("  Overlap_Total_%: (Common / Total distinct variants across both chemistries) * 100.\n")
    f.write("  Overlap_Fast_% / Overlap_SUP_%: (Common / Count_<Chemistry>) * 100 (retention).\n\n")
    f.write("=== Fast vs SUP Overall rsID Summary (Both Callers) ===\n")
    f.write("Description:\n")
    f.write("  Fast_rsID_% / SUP_rsID_%: Percentage of variants with rsID annotation.\n")
    f.write("  Unique_Fast_rsID_% / Unique_SUP_rsID_%: rsID percentage among unique variants.\n")
    f.write("  Common_rsID_%: rsID percentage among shared variants.\n\n")
    f.write("=== HAC vs SUP Overall Comparison (Both Callers) ===\n")
    f.write("Description:\n")
    f.write("  Count_HAC / Count_SUP: Number of variants for each chemistry.\n")
    f.write("  Common: Variants present in both chemistries.\n")
    f.write("  Unique_HAC / Unique_SUP: Variants exclusive to a chemistry.\n")
    f.write("  Overlap_Total_%: (Common / Total distinct variants across both chemistries) * 100.\n")
    f.write("  Overlap_HAC_% / Overlap_SUP_%: (Common / Count_<Chemistry>) * 100 (retention).\n\n")
    f.write("=== HAC vs SUP Overall rsID Summary (Both Callers) ===\n")
    f.write("Description:\n")
    f.write("  HAC_rsID_% / SUP_rsID_%: Percentage of variants with rsID annotation.\n")
    f.write("  Unique_HAC_rsID_% / Unique_SUP_rsID_%: rsID percentage among unique variants.\n")
    f.write("  Common_rsID_%: rsID percentage among shared variants.\n")

fast_sup_overall_comparison = f"{tsv_output}/fast_sup_overall_comparison.csv"
with open(fast_sup_overall_comparison, "w") as f:
    f.write("Caller,Basecalling_1,Basecalling_2,Count_Fast,Count_SUP,Common,Unique_Fast,Unique_SUP,Overlap_Total_%,Overlap_Fast_%,Overlap_SUP_%\n")
    callers = ["BCFtools", "Clair3"]
    fast_sup_results = [bcftools_fast_sup_results, clair3_fast_sup_results]
    for caller, (count1, count2, common, unique_1, unique_2, overlap_1_pct, overlap_2_pct, overlap_total_pct, rsid_1, rsid_2, rsid_common, rsid_unique_1, rsid_unique_2) in zip(callers, fast_sup_results):
        f.write(f"{caller},Fast,SUP,{count1},{count2},{common},{unique_1},{unique_2},{overlap_total_pct:.2f},{overlap_1_pct:.2f},{overlap_2_pct:.2f}\n")

fast_sup_overall_rsid = f"{tsv_output}/fast_sup_overall_rsid.csv"
with open(fast_sup_overall_rsid, "w") as f:
    f.write("Caller,Basecalling_1,Basecalling_2,Fast_rsID_%,SUP_rsID_%,Unique_Fast_rsID_%,Unique_SUP_rsID_%,Common_rsID_%\n")
    callers = ["BCFtools", "Clair3"]
    fast_sup_results = [bcftools_fast_sup_results, clair3_fast_sup_results]
    for caller, (count1, count2, common, unique_1, unique_2, overlap_1_pct, overlap_2_pct, overlap_total_pct, rsid_1, rsid_2, rsid_common, rsid_unique_1, rsid_unique_2) in zip(callers, fast_sup_results):
        f.write(f"{caller},Fast,SUP,{rsid_1:.2f},{rsid_2:.2f},{rsid_unique_1:.2f},{rsid_unique_2:.2f},{rsid_common:.2f}\n")

hac_sup_overall_comparison = f"{tsv_output}/hac_sup_overall_comparison.csv"
with open(hac_sup_overall_comparison, "w") as f:
    f.write("Caller,Basecalling_1,Basecalling_2,Count_HAC,Count_SUP,Common,Unique_HAC,Unique_SUP,Overlap_Total_%,Overlap_HAC_%,Overlap_SUP_%\n")
    callers = ["BCFtools", "Clair3"]
    hac_sup_results = [bcftools_hac_sup_results, clair3_hac_sup_results]
    for caller, (count1, count2, common, unique_1, unique_2, overlap_1_pct, overlap_2_pct, overlap_total_pct, rsid_1, rsid_2, rsid_common, rsid_unique_1, rsid_unique_2) in zip(callers, hac_sup_results):
        f.write(f"{caller},HAC,SUP,{count1},{count2},{common},{unique_1},{unique_2},{overlap_total_pct:.2f},{overlap_1_pct:.2f},{overlap_2_pct:.2f}\n")

hac_sup_overall_rsid = f"{tsv_output}/hac_sup_overall_rsid.csv"
with open(hac_sup_overall_rsid, "w") as f:
    f.write("Caller,Basecalling_1,Basecalling_2,HAC_rsID_%,SUP_rsID_%,Unique_HAC_rsID_%,Unique_SUP_rsID_%,Common_rsID_%\n")
    callers = ["BCFtools", "Clair3"]
    hac_sup_results = [bcftools_hac_sup_results, clair3_hac_sup_results]
    for caller, (count1, count2, common, unique_1, unique_2, overlap_1_pct, overlap_2_pct, overlap_total_pct, rsid_1, rsid_2, rsid_common, rsid_unique_1, rsid_unique_2) in zip(callers, hac_sup_results):
        f.write(f"{caller},HAC,SUP,{rsid_1:.2f},{rsid_2:.2f},{rsid_unique_1:.2f},{rsid_unique_2:.2f},{rsid_common:.2f}\n")

print(f"\nAll basecalling chemistry comparisons completed!")
print(f"Fast vs SUP overlap summary saved to: {summary_fast_sup_file}")
print(f"Fast vs SUP rsID summary saved to: {summary_fast_sup_rsid_file}")
print(f"HAC vs SUP overlap summary saved to: {summary_hac_sup_file}")
print(f"HAC vs SUP rsID summary saved to: {summary_hac_sup_rsid_file}")
print(f"Fast vs SUP overall comparison saved to: {fast_sup_overall_comparison}")
print(f"Fast vs SUP overall rsID summary saved to: {fast_sup_overall_rsid}")
print(f"HAC vs SUP overall comparison saved to: {hac_sup_overall_comparison}")
print(f"HAC vs SUP overall rsID summary saved to: {hac_sup_overall_rsid}")
print(f"Fast vs SUP detailed results saved to: {tsv_output_fast_sup}")
print(f"HAC vs SUP detailed results saved to: {tsv_output_hac_sup}")