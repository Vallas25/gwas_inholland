import pandas as pd
import numpy as np
from dataframe_operations import *
from plot_operations import create_manhattan_plot
from other_functions.SNP_array_validation import parse_code


def main():
    phenotype = "SPFP"
    phenotype_name = "Heat Stress 15-11 days Before Anthesis "

    #loading genotype data and setting index
    seq_data_path = "data/260708_SLS26003_Batch01_GT.xlsx"
    df_cross_2 = pd.read_excel(seq_data_path)
    df_cross_2 = df_cross_2.rename(columns={
            "Unnamed: 0": "Markers",
            "CHR": "Chromosome",
            "POS": "location"
            })
    df_cross_2 = df_cross_2.sort_values(["Chromosome", "location"]).reset_index(drop=True)

    # loading parental data
    path_cross_1 = "data/Sequencing_data_Inholland.xlsx"
    df_cross_1 = pd.read_excel(path_cross_1)
    df_cross_1 = df_cross_1.sort_values(["Chromosome", "location"]).reset_index(drop=True)

    #loading phenotype data
    ph_data_path = "data/Phenotype_data_CropXR_Tomato_Phenotyping_for_Heat_Tolerance.xlsx"
    df_pheno = pd.read_excel(ph_data_path, sheet_name=["Average pollen viability"])

    # merging dataframes
    parental_cross_1 = [
        "86", "188", "146", "127", "122", "103", "105", 
        "163", "206", "76", "87", "Parent1.1", "Parent2.1"
        ]
    df_cross_1_min = df_cross_1[parental_cross_1]
    merged = pd.merge(df_cross_1_min, df_cross_2, left_index=True, right_index=True)
    
    # creating dataframes for analasys
    meta_data = merged[["Chromosome", "location"]]
    parental_cols = merged.filter(like="ENZA-").columns.to_list()
    enza_parent = parental_cols[0]
    non_analysis_cols = parental_cols[1:] + ["Chromosome", "location"]
    analysis = merged.drop(columns=non_analysis_cols)

    impossible_genotype = [
    "103-M", "103-Z", "105-G", "122-R", "146-G", 
    "146-J", "146-R", "146-T", "146-X", "206-H"
    ]
    analysis = analysis.drop(columns=impossible_genotype)

    #filtering where all values in a col are failed
    analysis = analysis.loc[:, ~(analysis == "failed").all(axis=0)]

    #filtering all homozygotes
    mask = analysis.replace("failed", np.nan).nunique(axis=1) <= 1
    filtered = analysis[~mask]

    # creating genotype table
    markers = filtered.index.tolist()
    filtered_cols = filtered.columns.tolist()
    for name in parental_cross_1:
        filtered_cols.remove(name)

    filtered_cols = [c for c in filtered.columns if c not in parental_cross_1]
    filtered_cols.remove("Markers")
    filtered_cols.remove(enza_parent)

    combinations = {
            "A": ["A", "A"],
            "T": ["T", "T"],
            "C": ["C", "C"],
            "G": ["G", "G"],
            "R": ["A", "G"],
            "Y": ["C", "T"],
            "S": ["G", "C"],
            "W": ["A", "T"],
            "K": ["G", "T"],
            "M": ["A", "C"],
        }

    results = {}
    for col in filtered_cols:
        has_tolerant_allele = []
        parental_col = parse_code(col)
        parental_col = str(parental_col[0])

        for offspring, parent, p1, p2, penza in zip(filtered[col], filtered[parental_col], 
                                             filtered["Parent1.1"], filtered["Parent2.1"],
                                             filtered[enza_parent]):

            if "failed" in (offspring, parent, p1, p2, penza):
                has_tolerant_allele.append("failed")
                continue

            offspring_combination = combinations.get(offspring)
            parent_combination = combinations.get(parent)
            p1_combination = combinations.get(p1)
            p2_combination = combinations.get(p2)
            penza_combination = combinations.get(penza)

            allele_from_p1 = any(v in p1_combination for v in offspring_combination)
            allele_from_p2 = any(v in p2_combination for v in offspring_combination)
            allele_from_enza = any(v in penza_combination for v in offspring_combination)
            allele_in_parent = any(v in parent_combination for v in offspring_combination)

            if allele_from_p1 and allele_in_parent and not allele_from_p2 and not allele_from_enza:
                has_tolerant_allele.append("penelli_gene")

            elif allele_from_p1 and allele_in_parent:
                has_tolerant_allele.append("likely_penelli")

            elif not allele_from_p1:
                has_tolerant_allele.append("not_penelli")

            else:
                 has_tolerant_allele.append("ambiguous")

        results[col] = has_tolerant_allele

    result_df = pd.DataFrame(results, index=filtered.index)

    # transposing table
    df_geno_transposed = (result_df
            .T
            .rename_axis(index="Plant", columns=None)
            .reset_index())

    df_geno_transposed["F1BC2 Family"] = df_geno_transposed["Plant"].apply(lambda x: parse_code(x)[0])

    # filtering and grouping phenotype data
    df_pheno = df_pheno['Average pollen viability']
    df_pheno = df_pheno[df_pheno["Timing of Heat Stress"] == phenotype_name]
    df_pheno = df_pheno[~(df_pheno["F1BC2 Family"] == "ENZA")]
    df_pheno = df_pheno[["F1BC2 Family", "Average Pollen Viability"]]

    # merging geno- and phenotype
    merged = pd.merge(
        left=df_geno_transposed,
        right=df_pheno,
        on="F1BC2 Family"
        )

    location_grouped = group_by_location(merged, "Average Pollen Viability")

    p_values = get_p_values(location_grouped, phenotype="Average Pollen Viability")

    p_values = p_values.set_index("Markers")

    merged_p_values = pd.merge(meta_data, p_values, left_index=True, right_index=True)

    preped = prep_df_for_plotting(merged_p_values)

    create_manhattan_plot(preped, x_axis_name="location_offset", y_axis_name="-logp", phenotype=phenotype_name)    

if __name__ == "__main__":
    main()