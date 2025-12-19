import pandas as pd
import sys

# Helper to find the first matching column name from a list of candidates
def find_col(df, candidates):
    # First try exact matches
    for c in candidates:
        if c in df.columns:
            return c
    # Then try substring matching (helpful for headers with parentheses or extra text)
    for col in df.columns:
        for c in candidates:
            if c in col:
                return col
    return None

#-------------
# File paths
#-------------

rgi_file = "filtered_rgi_summary.xlsx"
strain_file = "Paper-strains.xlsx"
output_file = "AMR_Analysis_with_Phenotype_Statistics.xlsx"

#------------
# Load Excel files
#------------

rgi_df = pd.read_excel(rgi_file)
strain_df = pd.read_excel(strain_file)

#-----------
# Standardize column names
#-----------

rgi_df.columns = (
    rgi_df.columns
    .str.strip()
    .str.lower()
    .str.replace(" ", "_")
)

strain_df.columns = (
    strain_df.columns
    .str.strip()
    .str.lower()
    .str.replace(" ", "_")
)

# Detect common ARG-related column names in rgi_df and normalize to expected names
arg_col = find_col(rgi_df, ["antibiotic_resistance_genes", "arg", "gene", "gene_name", "amr_gene"]) 
amr_family_col = find_col(rgi_df, ["gene_family", "amr_gene_family", "amr_family"]) 
drug_class_col = find_col(rgi_df, ["drug_class", "drug", "drug_classification"]) 

if arg_col is None:
    print("Error: could not find ARG column in RGI file. Available columns:", list(rgi_df.columns))
    sys.exit(1)

rename_map = {}
if arg_col != "arg":
    rename_map[arg_col] = "arg"
if amr_family_col and amr_family_col != "amr_gene_family":
    rename_map[amr_family_col] = "amr_gene_family"
if drug_class_col and drug_class_col != "drug_class":
    rename_map[drug_class_col] = "drug_class"

if rename_map:
    rgi_df = rgi_df.rename(columns=rename_map)

# Determine expected column names (be permissive to common variations)
strain_col = find_col(strain_df, ["strains", "strain", "isolate", "sample"])
species_col = find_col(strain_df, ["species"])
phenotype_col = find_col(strain_df, ["phenotype", "pheno"])

if strain_col is None or species_col is None or phenotype_col is None:
    print("Error: expected columns not found in strain file. Available columns:", list(strain_df.columns))
    sys.exit(1)

# ------------
# Rename columns for clarity
#-------------

rgi_df = rgi_df.rename(columns={
    "antibiotic_resistance_genes": "arg",
    "gene_family": "amr_gene_family"
})

# ------------
# Select required columns
#-------------

strain_df = strain_df[[
    species_col,
    strain_col,
    phenotype_col,
]]

# ------------
# Merge datasets
#-------------
merged_df = pd.merge(
    rgi_df,
    strain_df,
    left_on=find_col(rgi_df, ["strains", "strain", "sample", "isolate"]),
    right_on=strain_col,
    how="left"
)

#------------
# Strain-level AMR statistics
#------------
strain_summary = (
    merged_df
    .groupby([species_col, strain_col, phenotype_col], as_index=False)
    .agg(
        antibiotic_resistance_genes=(
            "arg",
            lambda x: "; ".join(sorted(set(x.dropna())))
        ),
        drug_class=(
            "drug_class",
            lambda x: "; ".join(sorted(set(x.dropna())))
        ),
        amr_gene_family=(
            "amr_gene_family",
            lambda x: "; ".join(sorted(set(x.dropna())))
        ),
        total_args=("arg", "count")
        )
    
)

# ------------
# Phentype vs ARG count statistics
#-------------
phenotype_stats = (
    strain_summary
    .groupby("phenotype")
    .agg(
        num_strains=(strain_col, "count"),
        mean_ARGs=("total_args", "mean"),
        median_ARGs=("total_args", "median"),
        min_ARGs=("total_args", "min"),
        max_ARGs=("total_args", "max"),
        std_ARGs=("total_args", "std")
    )
    .reset_index()
    .round(2)
)   
# ------------
# Write to Excel
#-------------
with pd.ExcelWriter(output_file, engine="openpyxl") as writer:
    strain_summary.to_excel(
        writer,
        sheet_name="Strain_AMR_Summary",
        index=False
    )
    phenotype_stats.to_excel(
        writer,
        sheet_name="Phenotype_ARG_Statistics",
        index=False
    )
print("AMR analysis completed successfully")
print(f"Output file: {output_file}")