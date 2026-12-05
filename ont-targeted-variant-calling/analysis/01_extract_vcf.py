import csv
import os
import gzip

# Define path of the input VCF file and output TSV file
vcf_folder = "/path/to/project/Analysis/00_Curated"
vcf_folder_out = "/path/to/project/Analysis"
vcf_fast = f"{vcf_folder}/Fast"
vcf_hac = f"{vcf_folder}/HAC"
vcf_sup = f"{vcf_folder}/SUP"
vcf_output = f"{vcf_folder_out}/01_Extracted_Variants"
vcf_output_fast = f"{vcf_output}/Fast"
vcf_output_hac = f"{vcf_output}/HAC"
vcf_output_sup = f"{vcf_output}/SUP"

# Create output directories if they don't exist
os.makedirs(vcf_output_fast, exist_ok=True)
os.makedirs(vcf_output_hac, exist_ok=True)
os.makedirs(vcf_output_sup, exist_ok=True)

# Define VCF files for each tool
vcf_bcftools_fast = f"{vcf_fast}/bcftools_curated.vcf"
vcf_bcftools_hac = f"{vcf_hac}/bcftools_curated.vcf"
vcf_bcftools_sup = f"{vcf_sup}/bcftools_curated.vcf"
vcf_clair_fast = f"{vcf_fast}/clair3_curated.vcf"
vcf_clair_hac = f"{vcf_hac}/clair3_curated.vcf"
vcf_clair_sup = f"{vcf_sup}/clair3_curated.vcf"

def parse_info_field(info_str):
    """Parse INFO field into a dictionary"""
    info = {}
    for item in info_str.split(';'):
        if '=' in item:
            key, value = item.split('=', 1)
            info[key] = value
        else:
            # Handle flags (items without values)
            info[item] = True
    return info

def parse_format_field(format_str, sample_str):
    """Parse FORMAT and sample fields into a dictionary"""
    format_keys = format_str.split(':')
    sample_values = sample_str.split(':')
    
    # Handle cases where sample has fewer values than format keys
    sample_dict = {}
    for i, key in enumerate(format_keys):
        if i < len(sample_values):
            sample_dict[key] = sample_values[i]
        else:
            sample_dict[key] = '.'
    return sample_dict

def open_vcf_file(filepath):
    """Open VCF file, handling both .vcf and .vcf.gz formats"""
    if filepath.endswith('.gz'):
        return gzip.open(filepath, 'rt')
    else:
        return open(filepath, 'r')

def extract_variants_to_tsv(input_file, output_file, tool_name):
    """Extract variants from VCF file and write to TSV"""
    print(f"Processing {tool_name} variants from {input_file}")
    
    # Check if input file exists
    if not os.path.exists(input_file):
        print(f"Warning: Input file {input_file} not found. Skipping {tool_name}.")
        return
    
    # Determine if this is a Clair3 or bcftools file based on tool name
    is_clair3 = 'clair' in tool_name.lower()
    
    try:
        with open_vcf_file(input_file) as vcf, open(output_file, 'w', newline='') as out_tsv:
            writer = csv.writer(out_tsv, delimiter='\t')
            writer.writerow([
                'CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER',
                'DP', 'AC', 'AN', 'AF', 'GT', 'GQ', 'AD'
            ])
            
            variant_count = 0
            for line in vcf:
                if line.startswith('#'):
                    continue
                
                try:
                    fields = line.strip().split('\t')
                    if len(fields) < 8:
                        continue
                    
                    # Standard VCF fields
                    chrom = fields[0]
                    pos = fields[1]
                    id_field = fields[2]
                    ref = fields[3]
                    alt = fields[4]
                    qual = fields[5]
                    filter_field = fields[6]
                    info_str = fields[7]
                    
                    # Initialize variables
                    dp = '.'
                    ac = '.'
                    an = '.'
                    af = '.'
                    gt = '.'
                    gq = '.'
                    ad = '.'
                    
                    if is_clair3:
                        # Clair3 format: most info is in FORMAT/sample fields
                        if len(fields) >= 10:  # Has FORMAT and sample columns
                            format_str = fields[8]
                            sample_str = fields[9]
                            sample_data = parse_format_field(format_str, sample_str)
                            
                            # Extract values from sample data
                            gt = sample_data.get('GT', '.')
                            gq = sample_data.get('GQ', '.')
                            dp = sample_data.get('DP', '.')
                            ad = sample_data.get('AD', '.')
                            af = sample_data.get('AF', '.')
                            
                            # Calculate AC and AN from GT if available
                            if gt != '.' and gt != './.' and '/' in gt:
                                alleles = gt.replace('|', '/').split('/')
                                an = str(len(alleles))
                                ac = str(sum(1 for allele in alleles if allele != '0' and allele != '.'))
                    else:
                        # bcftools format: info is primarily in INFO field
                        info = parse_info_field(info_str)
                        
                        # Extract common INFO values
                        dp = info.get('DP', '.')
                        ac = info.get('AC', '.')
                        an = info.get('AN', '.')
                        af = info.get('AF', '.')
                        
                        # Calculate AF if not present but AC and AN are available
                        if af == '.' and ac != '.' and an != '.' and an != '0':
                            try:
                                af = str(round(float(ac) / float(an), 4))
                            except (ValueError, ZeroDivisionError):
                                af = '.'
                        
                        # Parse sample information if present
                        if len(fields) >= 10:  # Has FORMAT and sample columns
                            format_str = fields[8]
                            sample_str = fields[9]
                            sample_data = parse_format_field(format_str, sample_str)
                            
                            gt = sample_data.get('GT', '.')
                            gq = sample_data.get('GQ', '.')
                            
                            # Get AD from sample data if not in INFO
                            if 'AD' in sample_data:
                                ad = sample_data['AD']
                            
                            # If AF not in INFO, try to get it from sample data
                            if af == '.' and 'AF' in sample_data:
                                af = sample_data['AF']
                    
                    # Write variant to output
                    writer.writerow([
                        chrom, pos, id_field, ref, alt, qual, filter_field,
                        dp, ac, an, af, gt, gq, ad
                    ])
                    variant_count += 1
                            
                except Exception as e:
                    print(f"Warning: Error processing line in {input_file}: {e}")
                    continue
            
            print(f"Extracted {variant_count} variants from {tool_name}")
            
    except Exception as e:
        print(f"Error processing {input_file}: {e}")

# Extract bcftools variants for each category
extract_variants_to_tsv(vcf_bcftools_fast, f"{vcf_output_fast}/bcftools_variants.tsv", "bcftools_fast")
extract_variants_to_tsv(vcf_bcftools_hac, f"{vcf_output_hac}/bcftools_variants.tsv", "bcftools_hac")
extract_variants_to_tsv(vcf_bcftools_sup, f"{vcf_output_sup}/bcftools_variants.tsv", "bcftools_sup")
# Extract clair3 variants for each category
extract_variants_to_tsv(vcf_clair_fast, f"{vcf_output_fast}/clair3_variants.tsv", "clair3_fast")
extract_variants_to_tsv(vcf_clair_hac, f"{vcf_output_hac}/clair3_variants.tsv", "clair3_hac")
extract_variants_to_tsv(vcf_clair_sup, f"{vcf_output_sup}/clair3_variants.tsv", "clair3_sup")

print("All variant extractions completed successfully!")
