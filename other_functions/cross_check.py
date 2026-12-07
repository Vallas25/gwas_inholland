import pandas as pd
from SNP_array_validation import*
import plotly.express as px

def sort_by_position(df:pd.DataFrame) -> pd.DataFrame:
    return df.sort_values(["Chromosome", "location"]).reset_index(drop=True)

def main():
    # cross 1
    path_cross_1 = "data/Sequencing_data_Inholland.xlsx"
    df_cross_1 = pd.read_excel(path_cross_1)
    df_cross_1 = sort_by_position(df_cross_1)
    
    # cross 2
    path_cross_2 = "data/260708_SLS26003_Batch01_GT.xlsx"
    df_cross_2 = pd.read_excel(path_cross_2)
    df_cross_2 = df_cross_2.rename(columns={
        "Unnamed: 0": "Markers",
        "CHR": "Chromosome",
        "POS": "location"
        })
    df_cross_2 = sort_by_position(df_cross_2)

    # parents for cross 2
    from_cross_1 = ["86", "188", "146", "127", "122", "103", "105", "163", "206", "76", "87"]
    from_enza = df_cross_2.filter(like="ENZA-").columns.to_list()

    df_p_1 = df_cross_1[from_cross_1]
    df_cross_2 = df_cross_2.drop(from_enza, axis=1)

    # merging
    merged = pd.merge(df_p_1, df_cross_2, left_index=True, right_index=True)

    # getting cols
    all_cols = merged.columns.to_list()
    all_cols.remove("Markers")
    all_cols.remove("Chromosome")
    all_cols.remove("location")
    for parent in from_cross_1:
        all_cols.remove(parent)

    result = {}

    for col in all_cols:
        parental = parse_code(col)
        count = []

        for par, offspring in zip(merged[str(parental[0])], merged[col]):
            if par == "failed" or offspring == "failed":
                count.append("failed")
                continue
            count.append(not is_impossible_genotype(offspring, par, par))
        result[col] = count

    result_df = pd.DataFrame(result)

    # 1. Wide -> long
    long_df = result_df.melt(var_name="check", value_name="result")
    long_df["result"] = long_df["result"].astype(str)  # True/False/"failed" -> consistent strings

    # 2. Count outcomes per column
    counts = (
        long_df.groupby(["check", "result"])
        .size()
        .reset_index(name="count")
    )

    # 3. Plot
    fig = px.bar(
        counts,
        x="check",
        y="count",
        color="result",
        barmode="stack",   # or "group" for side-by-side bars
        color_discrete_map={"True": "green", "False": "red", "failed": "gray"},
        category_orders={"result": ["True", "False", "failed"]},
        title="mogelijkheid tot zelf bevruchting",
    )
    fig.update_layout(xaxis_tickangle=-45, xaxis_title=None, yaxis_title="Count")
    fig.show()


if __name__ == "__main__":
    main()