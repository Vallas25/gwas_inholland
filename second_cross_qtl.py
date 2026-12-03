import pandas as pd
import numpy as np
from dataframe_operations import *
from plot_operations import create_manhattan_plot
from other_functions.SNP_array_validation import is_impossible_genotype

def main():
    phenotype = "SPFP"

    #loading genotype data and setting index
    seq_data_path = "data/260708_SLS26003_Batch01_GT.xlsx"
    df_geno = pd.read_excel(seq_data_path)
    df_geno = df_geno.set_index("Markers")

    #loading phenotype data
    ph_data_path = "data/Phenotype_data_CropXR_Tomato_Phenotyping_for_Heat_Tolerance.xlsx"
    df_pheno = pd.read_excel(ph_data_path, sheet_name=["All phenotypic datacollection"])

    # creating dataframes for analasys
    meta_data = df_geno[["CHR", "POS"]]
    parental_cols = df_geno.filter(like="ENZA-").columns.to_list()
    non_analysis_cols = parental_cols + ["CHR", "POS"]
    analysis = df_geno.drop(columns=non_analysis_cols)

    #filtering rows where all values are "failed"
    non_parent_cols = [c for c in analysis.columns if c != "Parent1.2"]

    all_failed = (analysis[non_parent_cols] == "failed").all(axis=1)
    parent_failed = analysis["Parent1.2"] == "failed"

    analysis = analysis[~(all_failed | parent_failed)]

    #filtering where all values in a col are failed
    analysis = analysis.loc[:, ~(analysis == "failed").all(axis=0)]

    #filtering all homozygotes
    mask = analysis.replace("failed", np.nan).nunique(axis=1) <= 1
    filtered = analysis[~mask]

    # creating genotype table
    markers = filtered.index.tolist()
    filtered_cols = filtered.columns.tolist().remove("Parent1.2")

    filtered_cols = [c for c in filtered.columns if c != "Parent1.2"]

    results = {}
    for col in filtered_cols:
        has_tolerant_allele = []
        for offspring, parent in zip(filtered[col], filtered["Parent1.2"]):
            if offspring == "failed":
                has_tolerant_allele.append("failed")
            else:
                has_tolerant_allele.append(not is_impossible_genotype(offspring, parent))
        results[col] = has_tolerant_allele

    result_df = pd.DataFrame(results, index=filtered.index)

    # transposing table
    df_geno_transposed = (result_df
            .T
            .rename_axis(index="Plant", columns=None)
            .reset_index())

    # filtering and grouping phenotype data
    df_pheno = df_pheno['All phenotypic datacollection']
    
    df_pheno = df_pheno[(
        df_pheno["Phenotype"] == phenotype) & 
        ~(df_pheno["Value"] == "N.A.") &
        ~(df_pheno["Value"] == "NA") &
        ~(df_pheno["Value"] == "De afgeknakte")
                        ]

    print(df_pheno)
    
    grouped = df_pheno.groupby("Plant ID")["Value"].mean().reset_index()
    grouped = grouped.rename(columns={"Plant ID": "Plant"})
    grouped["Plant"] = grouped["Plant"].str.upper()

    # merging geno- and phenotype
    merged = pd.merge(
        left=df_geno_transposed,
        right=grouped,
        on="Plant"
        )

    location_grouped = group_by_location(merged, "Value")

    p_values = get_p_values(location_grouped, phenotype="Value")

    p_values = p_values.set_index("Markers")

    merged_p_values = pd.merge(meta_data, p_values, left_index=True, right_index=True)

    merged_p_values = merged_p_values.rename(columns={"CHR": "Chromosome", "POS": "location"})

    preped = prep_df_for_plotting(merged_p_values)

    create_manhattan_plot(preped, x_axis_name="location_offset", y_axis_name="-logp", phenotype="Seed production per fruit per plant")    

if __name__ == "__main__":
    main()