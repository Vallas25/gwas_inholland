import plotly.graph_objects as go
import pandas as pd
import numpy as np

def create_manhattan_plot(df: pd.DataFrame,
                          x_axis_name: str = "Location_offset",
                          y_axis_name: str = "-logp",
                          threshold: float = 7.3,
                          phenotype: str = ""):
    fig = go.Figure()

    colors = ["red", "violet", "blue", "green", "yellow", "orange"]

    chroms = sorted(df["chr_num"].unique())

    tick_vals = []   # midpoint of each chromosome
    tick_text = []   # chromosome label
    boundaries = []  # x position of the divider between chromosomes

    for i, chrom in enumerate(chroms):
        subset = df[df["chr_num"] == chrom]

        fig.add_trace(go.Scattergl(
            x=subset[x_axis_name],
            y=subset[y_axis_name],
            mode="markers",
            name=f"Chr {chrom}",
            marker=dict(color=colors[i % len(colors)], size=4),
        ))

        x_min, x_max = subset[x_axis_name].min(), subset[x_axis_name].max()
        tick_vals.append((x_min + x_max) / 2)
        tick_text.append(str(chrom))

        # Boundary at the start of every chromosome except the first
        if i > 0:
            boundaries.append(x_min)

    # Vertical separator lines between chromosomes
    for x in boundaries:
        fig.add_vline(
            x=x,
            line_width=1,
            line_dash="dot",
            line_color="grey",
            opacity=0.5,
        )

    # Threshold line
    fig.add_hline(
        y=threshold,
        line_dash="dash",
        line_color="orange",
        annotation_text=f"significantie niveau: {threshold}",
    )

    fig.update_layout(
        title=f"Manhattan Plot {phenotype}",
        xaxis=dict(
            title="Chromosoom",
            tickmode="array",
            tickvals=tick_vals,
            ticktext=tick_text,
            showgrid=False,
        ),
        yaxis_title=y_axis_name,
    )

    fig.show()
    fig.write_html("plots/manhattan_plot.html")

def create_genomic_heatmap(df: pd.DataFrame,
                           metadata: list = ["Markers", "Chromosome", "location", "chr_num"]):
    df = df.sort_values(["chr_num", "location"]).reset_index(drop=True)
    genotype = df.drop(columns=metadata).apply(pd.to_numeric, errors="coerce")
    n_rows, n_cols = genotype.shape
    z = genotype.values

    # Hover text: a plain 2D list of strings (robust to serialize)
    label_map = {0: "Parent 1", 1: "Parent 2", 2: "Heterozygous"}
    labels = np.full(z.shape, "Missing", dtype=object)
    for code, name in label_map.items():
        labels[z == code] = name
    markers = df["Markers"].astype(str).tolist()
    text = [[f"Marker: {m}<br>Genotype: {g}" for g in row]
            for m, row in zip(markers, labels)]

    fig = go.Figure(data=go.Heatmap(
        z=z,
        x=genotype.columns.astype(str).tolist(),
        y=list(range(n_rows)),
        text=text,
        colorscale=[
            [0.0, "#2166ac"], [1/3, "#2166ac"],
            [1/3, "#bdbdbd"], [2/3, "#bdbdbd"],
            [2/3, "#b2182b"], [1.0, "#b2182b"],
        ],
        zmin=-0.5,
        zmax=2.5,
        colorbar=dict(
            title="Genotype",
            tickvals=[0, 1, 2],
            ticktext=list(label_map.values()),
        ),
        hovertemplate="Plant: %{x}<br>%{text}<extra></extra>",
    ))

    # Chromosome blocks
    blocks = (
        df.reset_index()
          .groupby("chr_num", sort=True)
          .agg(start=("index", "min"), end=("index", "max"), name=("Chromosome", "first"))
          .reset_index()
    )

    strip_colors = ["#4d4d4d", "#a6a6a6"]
    tickvals, ticktext = [], []

    for i, row in enumerate(blocks.itertuples(index=False)):
        top, bottom = row.start - 0.5, row.end + 0.5

        fig.add_shape(
            type="rect", xref="paper", yref="y",
            x0=-0.012, x1=-0.002, y0=top, y1=bottom,
            fillcolor=strip_colors[i % 2], line_width=0,
        )
        if i > 0:
            fig.add_shape(
                type="line", xref="paper", yref="y",
                x0=0, x1=1, y0=top, y1=top,
                line=dict(color="black", width=1.5),
            )

        tickvals.append((row.start + row.end) / 2)
        ticktext.append(str(row.name).replace("SL4.0ch", ""))

    fig.update_layout(
        title="SNP Genotype Heatmap",
        xaxis_title="Plants",
        yaxis_title="Chromosome",
        template="plotly_white",
        height=750,
        margin=dict(l=110, b=110),
    )

    fig.update_yaxes(
        range=[n_rows - 0.5, -0.5],
        tickmode="array",
        tickvals=tickvals,
        ticktext=ticktext,
        showgrid=False,
        ticks="outside",
        ticklen=22,                      # pushes labels left, past the strip
        tickcolor="rgba(0,0,0,0)",       # makes the tick marks themselves invisible
    )

    # Show roughly 60 plant labels at most, so they don't overlap
    step = max(1, n_cols // 60)
    fig.update_xaxes(
        type="category",
        showgrid=False,
        showticklabels=True,
        tickangle=-90,
        tickfont=dict(size=9),
        dtick=step,
    )

    return fig

def create_stacked_bar_chart(df: pd.DataFrame, name: str= "Plant"):
    fig = go.Figure(data=[
        go.Bar(name="Possible", x=df[name], y=df["Possible_count"]),
        go.Bar(name="Impossible", x=df[name], y=df["impossible_count"]),
        go.Bar(name="Failed", x=df[name], y=df["failed_count"]),
        go.Bar(name="Parent failed", x=df[name], y=df["failed_parrent_count"])
    ])

    fig.update_layout(barmode='stack')
    fig.show()
    fig.write_html("plots/bar_chart.html")