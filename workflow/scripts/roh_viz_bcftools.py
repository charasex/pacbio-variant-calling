import os
import sys
import gzip
import shutil
import subprocess
import traceback
from collections import defaultdict
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

# Redirect stderr to the Snakemake log if defined
if getattr(snakemake, "log", None):
    sys.stderr = open(snakemake.log[0], "w")


def open_maybe_gzip(path):
    """Open a text file whether it is gzip-compressed (.gz) or plain text."""
    with open(path, "rb") as test_fh:
        is_gz = test_fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if is_gz else open(path, "r")


def parse_bcftools_roh(roh_path, min_len=0, min_qual=0.0):
    """Extract ROH regions (RG lines) from raw bcftools roh output (.txt or .txt.gz)."""
    records = []
    if not os.path.exists(roh_path) or os.path.getsize(roh_path) == 0:
        return pd.DataFrame(columns=["chrom", "start", "end", "length", "qual"])

    with open_maybe_gzip(roh_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            # Standard bcftools roh format: RG | Sample | Chrom | Start | End | Length | Markers | Quality
            if parts[0] == "RG" and len(parts) >= 8:
                chrom = parts[2]
                start = int(parts[3])
                end = int(parts[4])
                length = int(parts[5])
                qual = float(parts[7])
                if length >= min_len and qual >= min_qual:
                    records.append((chrom, start, end, length, qual))
            # Compatibility if pre-filtered into 4 columns (chrom, start, end, length)
            elif parts[0] not in ("RG", "ST") and len(parts) >= 4:
                records.append((parts[0], int(parts[1]), int(parts[2]), int(parts[3]), 99.0))

    return pd.DataFrame(records, columns=["chrom", "start", "end", "length", "qual"])


def compute_window_stats_from_vcf(vcf_path, window_size=10000, sample=None):
    """Compute DP, 0/1 SNP count, and het_rate per genomic window from the VCF."""
    if shutil.which("bcftools") is None:
        raise RuntimeError("bcftools not found in PATH. Add the conda: directive to the plot_roh rule.")

    # Check if the requested sample exists in the VCF (otherwise fall back to the 1st sample)
    if sample:
        res = subprocess.run(["bcftools", "query", "-l", vcf_path], capture_output=True, text=True)
        vcf_samples = res.stdout.strip().splitlines()
        if sample not in vcf_samples:
            sample = None

    cmd = ["bcftools", "query"]
    if sample:
        cmd.extend(["-s", str(sample)])
    cmd.extend(["-f", "%CHROM\t%POS\t[%GT]\t[%DP]\t%INFO/DP\n", vcf_path])

    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)

    het_counts = defaultdict(int)
    dp_sums = defaultdict(float)
    dp_counts = defaultdict(int)
    max_pos_by_chrom = defaultdict(int)

    het_genotypes = {"0/1", "1/0", "0|1", "1|0"}

    for line in proc.stdout:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        chrom = parts[0]
        pos = int(parts[1])
        gt = parts[2]

        if pos > max_pos_by_chrom[chrom]:
            max_pos_by_chrom[chrom] = pos

        win_idx = (pos - 1) // window_size
        key = (chrom, win_idx)

        if gt in het_genotypes:
            het_counts[key] += 1

        dp_val = None
        if len(parts) >= 4 and parts[3] not in ("", "."):
            try:
                dp_val = float(parts[3])
            except ValueError:
                pass
        if dp_val is None and len(parts) >= 5 and parts[4] not in ("", "."):
            try:
                dp_val = float(parts[4])
            except ValueError:
                pass

        if dp_val is not None:
            dp_sums[key] += dp_val
            dp_counts[key] += 1

    retcode = proc.wait()
    if retcode != 0:
        err_msg = proc.stderr.read()
        raise RuntimeError(f"bcftools query error ({retcode}): {err_msg}")

    rows = []
    for chrom, max_pos in max_pos_by_chrom.items():
        n_wins = (max_pos // window_size) + 1
        for w in range(n_wins):
            start = w * window_size
            end = start + window_size
            key = (chrom, w)
            snps = het_counts.get(key, 0)
            het_rate = snps / window_size
            dp = (dp_sums[key] / dp_counts[key]) if dp_counts.get(key, 0) > 0 else np.nan
            rows.append((chrom, start, end, dp, snps, het_rate))

    return pd.DataFrame(rows, columns=["chrom", "start", "end", "dp", "snps", "het_rate"])


try:
    window_size = int(getattr(snakemake.params, "window_size", 10000))
    min_chr_len = int(getattr(snakemake.params, "min_chr_len", getattr(snakemake.params, "min_contig_len", 5000000)))
    min_roh_len = int(getattr(snakemake.params, "min_roh_len", 10000))
    min_roh_qual = float(getattr(snakemake.params, "min_roh_qual", 30.0))

    sample_name = getattr(snakemake.wildcards, "sample", None)
    primary_name = getattr(snakemake.wildcards, "primary", "")

    roh_input = getattr(snakemake.input, "roh", snakemake.input[0])
    vcf_input = getattr(snakemake.input, "vcf", snakemake.input[1])

    # 1. Extract ROHs from raw bcftools roh output
    roh_df = parse_bcftools_roh(
        roh_input,
        min_len=min_roh_len,
        min_qual=min_roh_qual
    )

    # 2. Compute window-based stats from the VCF
    df = compute_window_stats_from_vcf(
        vcf_input,
        window_size=window_size,
        sample=sample_name
    )

    # Select major chromosomes/contigs (capped at the 25 largest)
    chrom_sizes = df.groupby("chrom")["end"].max().sort_values(ascending=False)
    main_chroms = chrom_sizes[chrom_sizes >= min_chr_len].head(25).index.tolist()
    if not main_chroms:
        main_chroms = chrom_sizes.head(10).index.tolist()

    df = df[df["chrom"].isin(main_chroms)]
    has_dp = df["dp"].notna().any()

    n_rows = max(1, len(main_chroms))
    v_space = min(0.03, 0.5 / max(1, n_rows - 1)) if n_rows > 1 else 0.02

    fig = make_subplots(
        rows=n_rows,
        cols=1,
        subplot_titles=main_chroms if main_chroms else ["No data"],
        vertical_spacing=v_space,
        specs=[[{"secondary_y": has_dp}] for _ in range(n_rows)]
    )

    for idx, chrom in enumerate(main_chroms, start=1):
        sub = df[df["chrom"] == chrom]
        mid_pos = (sub["start"] + sub["end"]) / 2

        fig.add_trace(
            go.Scatter(
                x=mid_pos,
                y=sub["het_rate"] * 1000,
                mode="lines",
                name="0/1 SNPs / kb",
                line=dict(width=1.2, color="#1f77b4"),
                showlegend=(idx == 1)
            ),
            row=idx, col=1, secondary_y=False
        )

        if has_dp:
            fig.add_trace(
                go.Scatter(
                    x=mid_pos,
                    y=sub["dp"],
                    mode="lines",
                    name="Depth (DP)",
                    line=dict(width=0.8, color="rgba(120,120,120,0.45)"),
                    showlegend=(idx == 1)
                ),
                row=idx, col=1, secondary_y=True
            )

        for _, row in roh_df[roh_df["chrom"] == chrom].iterrows():
            fig.add_vrect(
                x0=row["start"],
                x1=row["end"],
                fillcolor="red",
                opacity=0.25,
                line_width=0,
                row=idx, col=1
            )

        fig.update_yaxes(title_text="SNPs/kb", row=idx, col=1, secondary_y=False)
        if has_dp:
            fig.update_yaxes(title_text="DP", row=idx, col=1, secondary_y=True, showgrid=False)

    suffix = f"{sample_name} ({primary_name})" if primary_name else (sample_name or "")
    fig.update_layout(
        height=240 * n_rows,
        title=f"Heterozygosity (SNPs/kb), Coverage, and ROH — {suffix}".strip(" —"),
        template="plotly_white"
    )

    out_html = getattr(snakemake.output, "roh_plot", snakemake.output[0])
    fig.write_html(out_html)

except Exception:
    traceback.print_exc()
    sys.exit(1)