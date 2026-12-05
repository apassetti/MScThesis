import pandas as pd
import os
import time
from Bio import Entrez

# Define the path to the TSV files
base_folder = "/path/to/project/Analysis"
tsv_folder = f"{base_folder}/02_Comparison"
tsv_fast = f"{tsv_folder}/Fast"
tsv_hac = f"{tsv_folder}/HAC"
tsv_sup = f"{tsv_folder}/SUP"

tsv_output = f"{base_folder}/03_Unique"
tsv_output_fast = f"{tsv_output}/Fast"
tsv_output_hac = f"{tsv_output}/HAC"
tsv_output_sup = f"{tsv_output}/SUP"

# Make output directories if they don't exist
os.makedirs(tsv_output_fast, exist_ok=True)
os.makedirs(tsv_output_hac, exist_ok=True)
os.makedirs(tsv_output_sup, exist_ok=True)

# Define the key column to identify rsID variants
key_col = "ID"

Entrez.email = "your.email@example.com"


def query_clinvar_by_rsid(rsid, retries=3, delay=0.5):
    """Return (clinvar_id, classification, molecular_consequence_str).

    If no record is found, returns (None, None, None).
    Uses NCBI Entrez E-utilities via Biopython.
    """
    term = str(rsid).strip()
    if not term:
        return None, None, None

    for attempt in range(retries):
        try:
            handle = Entrez.esearch(db="clinvar", term=term)
            record = Entrez.read(handle)
            handle.close()

            id_list = record.get("IdList", [])
            if not id_list:
                return None, None, None

            clinvar_id = id_list[0]

            handle = Entrez.esummary(db="clinvar", id=clinvar_id, retmode="xml")
            record = Entrez.read(handle)
            handle.close()

            summary = record["DocumentSummarySet"]["DocumentSummary"][0]

            # Primary classification from germline_classification
            classification = None
            germline_class = summary.get("germline_classification", {})
            if isinstance(germline_class, dict):
                classification = germline_class.get("description")

            # Molecular consequences: prefer explicit list if present
            mc_list = summary.get("molecular_consequence_list")
            molecular_consequence_str = None
            if isinstance(mc_list, (list, tuple)):
                molecular_consequence_str = ", ".join(str(x) for x in mc_list if x)
            else:
                molecular_consequence = summary.get("molecular_consequence", {})
                if isinstance(molecular_consequence, dict):
                    molecular_consequence_str = molecular_consequence.get("description")

            # If no germline classification but a molecular consequence exists,
            # use that as a fallback classification label.
            if not classification and molecular_consequence_str:
                classification = molecular_consequence_str

            return clinvar_id, classification, molecular_consequence_str
        except Exception as e:
            if attempt == retries - 1:
                print(f"ERROR querying ClinVar for {term}: {e}")
                return None, None, None
            time.sleep(delay)


def write_clinvar_annotation(output_dir, rsid, clinvar_id, classification):
    """(Deprecated) Kept for backward compatibility if needed."""
    os.makedirs(output_dir, exist_ok=True)
    filename = os.path.join(output_dir, f"{rsid}.clinvar.txt")
    with open(filename, "w") as f:
        f.write(f"rsID: {rsid}\n")
        if clinvar_id is not None:
            f.write(f"ClinVar ID: {clinvar_id}\n")
        else:
            f.write("ClinVar ID: NA\n")
        if classification:
            f.write(f"Classification: {classification}\n")
        else:
            f.write("Classification: NA\n")


# Parse rsID in the tsv files and write a clinvar annotation file
def annotate_tsv_with_clinvar(tsv_path, output_dir):

    if not os.path.exists(tsv_path):
        print(f"WARNING: TSV not found for ClinVar annotation → {tsv_path}")
        return

    df = pd.read_csv(tsv_path, sep="\t")
    if key_col not in df.columns:
        print(f"WARNING: Missing column '{key_col}' in {tsv_path} (ClinVar step)")
        return

    # Normalize IDs to strings and keep only rsIDs
    ids = (
        df[key_col]
        .astype(str)
        .str.strip()
        .loc[lambda s: s.str.match(r"^rs\d+$", na=False)]
        .unique()
    )

    print(f"Found {len(ids)} unique rsIDs in {tsv_path} for ClinVar lookup")

    if len(ids) == 0:
        return

    os.makedirs(output_dir, exist_ok=True)
    base = os.path.basename(tsv_path)
    out_name = os.path.splitext(base)[0] + ".clinvar.tsv"
    out_path = os.path.join(output_dir, out_name)

    lines = []
    for i, rsid in enumerate(ids, start=1):
        clinvar_id, classification, mc_str = query_clinvar_by_rsid(rsid)
        if clinvar_id is None and classification is None and mc_str is None:
            continue
        lines.append(
            f"{rsid}\t{clinvar_id if clinvar_id is not None else 'NA'}\t{classification if classification else 'NA'}\t{mc_str if mc_str else 'NA'}"
        )
        if i % 3 == 0:
            time.sleep(0.4)

    # If no rsID had any ClinVar record, do not create the file
    if not lines:
        return

    with open(out_path, "w") as out:
        out.write("rsID\tClinVarID\tClassification\tMolecularConsequence\n")
        for line in lines:
            out.write(line + "\n")

def extract_rsID_variants(input_file, output_file):
    if not os.path.exists(input_file):
        print(f"WARNING: File not found → {input_file}")
        return

    df = pd.read_csv(input_file, sep='\t')

    if key_col not in df.columns:
        print(f"WARNING: Missing column '{key_col}' in {input_file}")
        return 

    df[key_col] = df[key_col].astype(str)
    rsIDVariants = df[df[key_col].str.match(r"^rs\d+$", na=False)]

    rsIDVariants.to_csv(output_file, sep='\t', index=False)
    print(f"Saved rsID variants → {output_file}")


print("Extracting unique variants")

def extract_no_rsID_variants(input_file, output_file):
    if not os.path.exists(input_file):
        print(f"WARNING: File not found → {input_file}")
        return

    df = pd.read_csv(input_file, sep='\t')

    if key_col not in df.columns:
        print(f"WARNING: Missing column '{key_col}' in {input_file}")
        return

    df[key_col] = df[key_col].astype(str)
    no_rsIDVariants = df[~df[key_col].str.match(r"^rs\d+$", na=False)]

    no_rsIDVariants.to_csv(output_file, sep='\t', index=False)


models = [
    ("Fast", tsv_fast, tsv_output_fast),
    ("HAC",  tsv_hac,  tsv_output_hac),
    ("SUP",  tsv_sup,  tsv_output_sup),
]

tools = [
    ("bcftools", "unique_bcftools.tsv"),
    ("clair3",   "unique_clair3.tsv"),
]


print("Extracting unique rsID and no-rsID variants for each model and tool...")

for model_name, model_input_dir, model_output_dir in models:
    for tool_name, tool_file in tools:
        input_file = f"{model_input_dir}/{tool_file}"
        rsid_output = f"{model_output_dir}/unique_{tool_name}_rsID.tsv"
        no_rsid_output = f"{model_output_dir}/unique_{tool_name}_no_rsID.tsv"

        extract_rsID_variants(input_file, rsid_output)
        extract_no_rsID_variants(input_file, no_rsid_output)

        # After creating the rsID-only TSV, annotate its rsIDs with ClinVar
        annotate_tsv_with_clinvar(rsid_output, model_output_dir)

# Create a summary file with counts of unique variants for each model and tool
summary_path = f"{tsv_output}/unique_summary.tsv"
with open(summary_path, "w") as summary:
    summary.write("Model\tTool\tUnique_rsID_Count\tUnique_no_rsID_Count\n")
    for model_name, model_input_dir, model_output_dir in models:
        for tool_name, tool_file in tools:
            rsid_output = f"{model_output_dir}/unique_{tool_name}_rsID.tsv"
            no_rsid_output = f"{model_output_dir}/unique_{tool_name}_no_rsID.tsv"

            rsid_count = 0
            no_rsid_count = 0

            if os.path.exists(rsid_output):
                df_rsID = pd.read_csv(rsid_output, sep='\t')
                rsid_count = len(df_rsID)

            if os.path.exists(no_rsid_output):
                df_no_rsID = pd.read_csv(no_rsid_output, sep='\t')
                no_rsid_count = len(df_no_rsID)

            summary.write(f"{model_name}\t{tool_name}\t{rsid_count}\t{no_rsid_count}\n")