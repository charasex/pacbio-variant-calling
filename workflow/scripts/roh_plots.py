import pandas as pd
import plotly.graph_objects as go
import plotly.express as px

roh_path = snakemake.input["roh_bed"]
win_path = snakemake.input["poly_win"]
fai_path = snakemake.input["fai"]
min_chr_len = int(snakemake.params["min_chr_len"])

fai = pd.read_csv(
    fai_path,
    sep="\t",
    header=None,
    names=["chrom", "length", "offset", "line_bases", "line_width"]
)
major_chrs = fai[fai["length"] >= min_chr_len].copy()

win_df = pd.read_csv(win_path, sep="\t")
roh_df = pd.read_csv(
    roh_path,
    sep="\t",
    header=None,
    names=["chrom", "start", "end", "length", "quality"]
)
roh_df = roh_df[roh_df["chrom"].isin(major_chrs["chrom"])].copy()

# 1. Manhattan plot: ROH overlaid on SNP density
fig_manhattan = go.Figure()
offset = 0
xticks, xlabels = [], []
colors = ["#4a5568", "#a0aec0"]

for i, (chrom, length) in enumerate(zip(major_chrs["chrom"], major_chrs["length"])):
    sub_win = win_df[win_df["chrom"] == chrom]
    pos_win = (sub_win["start"] + sub_win["end"]) / 2 + offset
    fig_manhattan.add_trace(go.Scattergl(
        x=pos_win,
        y=sub_win["snp_density_per_kb"],
        mode="markers",
        marker=dict(size=3, color=colors[i % 2]),
        name="SNP Density",
        showlegend=(i == 0)
    ))

    sub_roh = roh_df[roh_df["chrom"] == chrom]
    for roh in sub_roh.itertuples():
        fig_manhattan.add_vrect(
            x0=roh.start + offset,
            x1=roh.end + offset,
            fillcolor="rgba(220, 38, 38, 0.30)",
            line_width=0,
            layer="below"
        )

    xticks.append(offset + length / 2)
    xlabels.append(chrom)
    offset += length

# Dummy legend entry for ROH regions
fig_manhattan.add_trace(go.Scatter(
    x=[None],
    y=[None],
    mode="markers",
    marker=dict(size=10, color="rgba(220, 38, 38, 0.5)", symbol="square"),
    name="ROH Regions (bcftools)"
))

fig_manhattan.update_xaxes(tickvals=xticks, ticktext=xlabels)
fig_manhattan.update_yaxes(title_text="SNP Density (SNPs / callable kb)")
fig_manhattan.update_layout(
    height=480,
    title=f"ROH Regions Overlaid on SNP Density - {snakemake.wildcards.sample}",
    template="plotly_white"
)
fig_manhattan.write_html(snakemake.output["manhattan_roh"])

# 2. Histogram / size distribution of ROH segments
if len(roh_df) > 0:
    roh_df["length_kb"] = roh_df["length"] / 1000.0
    fig_hist = px.histogram(
        roh_df,
        x="length_kb",
        nbins=40,
        labels={"length_kb": "ROH Segment Length (kb)", "count": "Number of Segments"},
        title=f"ROH Length Distribution (N = {len(roh_df)}) - {snakemake.wildcards.sample}",
        color_discrete_sequence=["#dc2626"],
        template="plotly_white"
    )
else:
    fig_hist = go.Figure()
    fig_hist.update_layout(
        title=f"No ROH segments detected - {snakemake.wildcards.sample}",
        template="plotly_white"
    )

fig_hist.write_html(snakemake.output["hist_roh"])