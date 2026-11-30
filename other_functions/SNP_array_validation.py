import pandas as pd
import re

def check_replicates(df: pd.DataFrame, replicates: list[str]) -> dict:
    # checks if replicates contain the same nucleotides
    result = {}
    for replicate in replicates:
        rep_df = df.filter(like= replicate)
        cols = rep_df.columns.to_list()
        rep_df = rep_df[~(rep_df.eq("failed").any(axis=1))]
        total = len(rep_df)
        non_double = int((rep_df[cols[0]] != rep_df[cols[1]]).sum())
        result[replicate] = (
            f"total cols: {total}",
            f"non complacant: {non_double}",
            f"percent: {non_double*100/total}"
        )
    return result

def is_imposibe_genotype(letter:str, Parent_1:list[str,str], Parent_2:str=None)->bool:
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

    if Parent_2 != None:
        if any(map(lambda v: v in Parent_1, nucleotides)):
            return False
        return True

    p_2_nucleotides = combinations.get(Parent_2)

    if any(map(lambda v: v in Parent_1, nucleotides)) or any(map(lambda v: v in p_2_nucleotides, nucleotides)):
        return False
    return True

def parse_code(s):
    match = re.search(r"(\d+)\D*?([A-Za-z]+)", s)
    if not match:
        return None
    return int(match.group(1)), match.group(2)


if __name__ == "__main__":
    path = "data/260708_SLS26003_Batch01_GT.xlsx"
    replicates = ["86-O", "86-W", "87-B", "103-K", "105-B", "122-N"]
    df = pd.read_excel(path)
    total = len(df)

    print(check_replicates(df, replicates))
