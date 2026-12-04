import gzip
import numpy as np
import pandas as pd
import pysam
import plotly.graph_objects as go
from plotly.subplots import make_subplots

bam_path = snakemake.input["bam"]
regions_path = snakemake.input["regions"]
fai_path = snakemake.input["fai"]
win_size = int(snakemake.params["window_size"])
min_chr_len = int(snakemake.params["min_chr_len"])

# 1. Load chromosome lengths from the .fai index file
fai = pd.read_csv(
    fai_path,
    sep="\t",
    header=None,
    names=["chrom", "length", "offset", "line_bases", "line_width"]
)
major_chrs = fai[fai["length"] >= min_chr_len].copy()
chr_lengths = dict(zip(major_chrs["chrom"], major_chrs["length"]))

# 2. Count reads (unique, multi-mapped, unmapped) and mapping quality (MQ) per window
mq_sums = {chrom: np.zeros((length // win_size) + 1, dtype=np.float64) for chrom, length in chr_lengths.items()}
mq_counts = {chrom: np.zeros((length // win_size) + 1, dtype=np.int64) for chrom, length in chr_lengths.items()}

total_records = 0
unique_mapped = 0
multimapped = 0
unmapped = 0
supplementary = 0

with pysam.AlignmentFile(bam_path, "rb") as bam:
    for read in bam.fetch(until_eof=True):
        total_records += 1
        if read.is_unmapped:
            unmapped += 1
            continue
        if read.is_secondary:
            multimapped += 1
            continue
        if read.is_supplementary:
            supplementary += 1
            continue

        # Primary alignment
        if read.mapping_quality > 0:
            unique_mapped += 1
        else:
            multimapped += 1

        chrom = read.reference_name
        if chrom in mq_sums:
            midpoint = (read.reference_start + read.reference_end) // 2
            win_idx = min(midpoint // win_size, len(mq_sums[chrom]) - 1)
            mq_sums[chrom][win_idx] += read.mapping_quality
            mq_counts[chrom][win_idx] += 1

summary_df = pd.DataFrame([{
    "sample": snakemake.wildcards.sample,
    "haplotype": snakemake.wildcards.genome,
    "total_bam_records": total_records,
    "unique_mapped_reads (MQ>0)": unique_mapped,
    "multimapped_or_secondary (MQ=0/sec)": multimapped,
    "supplementary_alignments": supplementary,
    "unmapped_reads": unmapped,
    "pct_unique_mapped": round(100 * unique_mapped / max(total_records, 1), 2)
}])
summary_df.to_csv(snakemake.output["summary"], sep="\t", index=False)

# 3. Merge with mosdepth window coverage
cov_df = pd.read_csv(regions_path, sep="\t", header=None, names=["chrom", "start", "end", "mean_cov"])
cov_df = cov_df[cov_df["chrom"].isin(chr_lengths)].copy()
cov_df["win_idx"] = cov_df["start"] // win_size

mean_mq_list = []
for row in cov_df.itertuples():
    chrom, idx = row.chrom, row.win_idx
    if idx < len(mq_counts[chrom]) and mq_counts[chrom][idx] > 0:
        mean_mq_list.append(mq_sums[chrom][idx] / mq_counts[chrom][idx])
    else:
        mean_mq_list.append(np.nan)
cov_df["mean_mq"] = mean_mq_list
cov_df.to_csv(snakemake.output["win_tsv"], sep="\t", index=False)

# 4. Dual-track Manhattan plot (MQ + Coverage)
fig = make_subplots(
    rows=2,
    cols=1,
    shared_xaxes=True,
    vertical_spacing=0.08,
    subplot_titles=(
        "Mean Mapping Quality (MAPQ - 100 kb windows)",
        "Mean mosdepth Coverage (X - 100 kb windows)"
    )
)

offset = 0
xticks, xlabels = [], []
colors = ["#1f77b4", "#6baed6"]

for i, (chrom, length) in enumerate(zip(major_chrs["chrom"], major_chrs["length"])):
    sub_df = cov_df[cov_df["chrom"] == chrom]
    pos = (sub_df["start"] + sub_df["end"]) / 2 + offset
    color = colors[i % 2]
    fig.add_trace(
        go.Scattergl(
            x=pos,
            y=sub_df["mean_mq"],
            mode="markers",
            marker=dict(size=3, color=color),
            name=chrom,
            showlegend=False
        ),
        row=1,
        col=1
    )
    fig.add_trace(
        go.Scattergl(
            x=pos,
            y=sub_df["mean_cov"],
            mode="markers",
            marker=dict(size=3, color=color),
            name=chrom,
            showlegend=False
        ),
        row=2,
        col=1
    )
    xticks.append(offset + length / 2)
    xlabels.append(chrom)
    offset += length

fig.update_xaxes(tickvals=xticks, ticktext=xlabels, row=2, col=1)
fig.update_yaxes(title_text="MAPQ", row=1, col=1)
fig.update_yaxes(title_text="Coverage (X)", row=2, col=1)
fig.update_layout(
    height=700,
    title=f"Mapping Quality & Coverage - {snakemake.wildcards.sample} ({snakemake.wildcards.genome})",
    template="plotly_white"
)
fig.write_html(snakemake.output["plot"])