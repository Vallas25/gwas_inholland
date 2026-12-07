import pandas as pd
import re
import sys
from pathlib import Path

# importing plotoperations from parent dir
sys.path.append(str(Path(__file__).resolve().parent.parent))
from plot_operations import create_stacked_bar_chart

def check_replicates(df: pd.DataFrame, replicates: list[str]) -> dict:
    # checks if replicates contain the same nucleotides
    result = {}
    for replicate in replicates:
        rep_df = df.filter(like= replicate)
        cols = rep_df.columns.to_list()

        # filtering out all rows containing failed 
        rep_df = rep_df[~(rep_df.eq("failed").any(axis=1))]
        total = len(rep_df)

        #counts all non double rows
        non_double = int((rep_df[cols[0]] != rep_df[cols[1]]).sum())
        result[replicate] = (
            f"total cols: {total}",
            f"non complacant: {non_double}",
            f"percent: {non_double*100/total}"
        )
    return result

def is_impossible_genotype(letter:str, Parent_1:str, Parent_2:str=None)->bool:
    #returns bool if genotype of offspring is correstponts with parental genotype
    # IUPAC letters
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
    nucleotides = combinations.get(letter)
    p_1_nucleotides = combinations.get(Parent_1)

    # checks if one letter is in every list
    if Parent_2 is None:
        return not any(map(lambda v: v in p_1_nucleotides, nucleotides))

    p_2_nucleotides = combinations.get(Parent_2)

    return not (any(map(lambda v: v in p_1_nucleotides, nucleotides)) and any(map(lambda v: v in p_2_nucleotides, nucleotides)))

def parse_code(s):
    # returns tuple containing numbers and letters of plant codes
    match = re.search(r"(\d+)\D*?([A-Za-z]+)", s)
    if not match:
        return None
    return int(match.group(1)), match.group(2)

def get_impossible_genotypes(df:pd.DataFrame) -> pd.DataFrame:
    df_cols = df.columns.to_list()
    enza_parents = df.filter(like="ENZA-").columns.to_list()
    other_parents = ["86", "188", "146", "127", "122", "103", "105", "163", "206", "76", "87"]
    meta_data = ["Markers", "Chromosome", "location"] + enza_parents + other_parents
    for name in meta_data:
        df_cols.remove(name)

    plant_name = []
    failed = []
    parent_failed = []
    possible = []
    impossible = []

    for col in df_cols:
        failed_count = 0
        possible_count = 0
        impossible_count = 0
        parent_count = 0

        parent = parse_code(col)
        parent_col = str(parent[0])

        for offspring, parent_1, parent_2 in zip(df[col], df[parent_col], df[enza_parents[1]]):
            if parent_1 == "failed" or parent_2 == "failed":
                parent_count += 1
            elif offspring == "failed":
                failed_count += 1
            elif is_impossible_genotype(offspring, parent_1, parent_2):
                impossible_count += 1
            else:
                possible_count += 1

        plant_name.append(col)
        failed.append(failed_count)
        possible.append(possible_count)
        impossible.append(impossible_count)
        parent_failed.append(parent_count)
    
    return pd.DataFrame({
        "Plant": plant_name,
        "failed_count": failed,
        "Possible_count": possible,
        "impossible_count": impossible,
        "failed_parrent_count": parent_failed,
        })


if __name__ == "__main__":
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

    # merging dataframes
    parental_cross_1 = [
            "86", "188", "146", "127", "122", "103", "105", "163", "206", "76", "87"
            ]
    df_cross_1_min = df_cross_1[parental_cross_1]
    merged = pd.merge(df_cross_1_min, df_cross_2, left_index=True, right_index=True)

    analysis = get_impossible_genotypes(merged)

    create_stacked_bar_chart(analysis)
