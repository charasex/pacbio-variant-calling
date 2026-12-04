import gzip
import numpy as np
import pandas as pd
import plotly.graph_objects as go

vcf_path = snakemake.input["vcf"]
callable_path = snakemake.input["callable_bed"]
fai_path = snakemake.input["fai"]
win_size = int(snakemake.params["window_size"])
min_chr_len = int(snakemake.params["min_chr_len"])

fai = pd.read_csv(
    fai_path,
    sep="\t",
    header=None,
    names=["chrom", "length", "offset", "line_bases", "line_width"]
)
major_chrs = fai[fai["length"] >= min_chr_len].copy()
chr_lengths = dict(zip(major_chrs["chrom"], major_chrs["length"]))

# Initialize window-based arrays (e.g., 100 kb windows)
callable_bins = {c: np.zeros((l // win_size) + 1, dtype=np.int64) for c, l in chr_lengths.items()}
snp_bins = {c: np.zeros((l // win_size) + 1, dtype=np.int64) for c, l in chr_lengths.items()}
pi_num_bins = {c: np.zeros((l // win_size) + 1, dtype=np.float64) for c, l in chr_lengths.items()}

# 1. Count callable sites per window from callable_regions.bed.gz
with gzip.open(callable_path, "rt") as file_handle:
    for line in file_handle:
        parts = line.rstrip("\n").split("\t")
        chrom = parts[0]
        if chrom not in callable_bins:
            continue
        start, end = int(parts[1]), int(parts[2])
        win_start = start // win_size
        win_end = (end - 1) // win_size
        for w in range(win_start, min(win_end + 1, len(callable_bins[chrom]))):
            overlap_start = max(start, w * win_size)
            overlap_end = min(end, (w + 1) * win_size)
            if overlap_end > overlap_start:
                callable_bins[chrom][w] += (overlap_end - overlap_start)

# 2. Read biallelic SNPs within callable regions and compute Theta Pi
# For a diploid individual: pi = 1 at heterozygous sites (0/1), 0 at homozygous sites (0/0 or 1/1)
# Generalized to N samples: pi_site = 2 * p * (1 - p) * (n / (n - 1))
with gzip.open(vcf_path, "rt") as file_handle:
    for line in file_handle:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        chrom = parts[0]
        if chrom not in snp_bins:
            continue
        ref, alt = parts[3], parts[4]
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
            continue  # Keep only biallelic SNPs

        pos0 = int(parts[1]) - 1
        w = pos0 // win_size
        if w >= len(snp_bins[chrom]) or callable_bins[chrom][w] == 0:
            continue

        # Extract genotyped alleles
        alleles = []
        for gt_field in parts[9:]:
            gt = gt_field.split(":")[0]
            for allele in gt.replace("|", "/").split("/"):
                if allele in ("0", "1"):
                    alleles.append(int(allele))
        n = len(alleles)
        if n >= 2:
            p = sum(alleles) / n
            pi_site = 2.0 * p * (1.0 - p) * (n / (n - 1))
            snp_bins[chrom][w] += 1
            pi_num_bins[chrom][w] += pi_site

# 3. Assemble window, chromosome, and sample summary tables
win_rows = []
chr_rows = []

for chrom, length in zip(major_chrs["chrom"], major_chrs["length"]):
    n_bins = len(callable_bins[chrom])
    for w in range(n_bins):
        start = w * win_size
        end = min((w + 1) * win_size, length)
        callable_sites = int(callable_bins[chrom][w])
        n_snps = int(snp_bins[chrom][w])
        theta_pi = (pi_num_bins[chrom][w] / callable_sites) if callable_sites > 0 else np.nan
        snp_density = (n_snps / (callable_sites / 1000.0)) if callable_sites > 0 else np.nan  # SNPs per callable kb
        win_rows.append((chrom, start, end, callable_sites, n_snps, snp_density, theta_pi))

    total_callable = int(callable_bins[chrom].sum())
    total_snps = int(snp_bins[chrom].sum())
    chr_pi = (pi_num_bins[chrom].sum() / total_callable) if total_callable > 0 else np.nan
    chr_density = (total_snps / (total_callable / 1000.0)) if total_callable > 0 else np.nan
    chr_rows.append({
        "sample": snakemake.wildcards.sample,
        "chromosome": chrom,
        "chromosome_length": length,
        "n_sites_callable": total_callable,
        "n_snps": total_snps,
        "snp_density_per_kb": round(chr_density, 4) if not np.isnan(chr_density) else np.nan,
        "theta_pi": round(chr_pi, 6) if not np.isnan(chr_pi) else np.nan
    })

win_df = pd.DataFrame(
    win_rows,
    columns=["chrom", "start", "end", "n_sites_callable", "n_snps", "snp_density_per_kb", "theta_pi"]
)
chr_df = pd.DataFrame(chr_rows)

total_length = chr_df["chromosome_length"].sum()
total_callable_all = chr_df["n_sites_callable"].sum()
total_snps_all = chr_df["n_snps"].sum()
total_pi_num = sum(pi_num_bins[c].sum() for c in chr_lengths)

sample_df = pd.DataFrame([{
    "sample": snakemake.wildcards.sample,
    "genome_length_analyzed": total_length,
    "n_sites_callable": total_callable_all,
    "n_snps": total_snps_all,
    "snp_density_per_kb": round(total_snps_all / max(total_callable_all / 1000.0, 1), 4),
    "theta_pi": round(total_pi_num / max(total_callable_all, 1), 6)
}])

win_df.to_csv(snakemake.output["win_table"], sep="\t", index=False)
chr_df.to_csv(snakemake.output["chr_table"], sep="\t", index=False)
sample_df.to_csv(snakemake.output["sample_table"], sep="\t", index=False)


# 4. Manhattan plots (Theta Pi & SNP density)
def make_manhattan(df, y_col, y_label, title, out_html, colors):
    fig = go.Figure()
    offset = 0
    xticks, xlabels = [], []
    for i, (chrom, length) in enumerate(zip(major_chrs["chrom"], major_chrs["length"])):
        sub_df = df[df["chrom"] == chrom]
        pos = (sub_df["start"] + sub_df["end"]) / 2 + offset
        fig.add_trace(go.Scattergl(
            x=pos,
            y=sub_df[y_col],
            mode="markers",
            marker=dict(size=4, color=colors[i % 2]),
            name=chrom,
            showlegend=False
        ))
        xticks.append(offset + length / 2)
        xlabels.append(chrom)
        offset += length
    fig.update_xaxes(tickvals=xticks, ticktext=xlabels)
    fig.update_yaxes(title_text=y_label)
    fig.update_layout(height=450, title=title, template="plotly_white")
    fig.write_html(out_html)


make_manhattan(
    win_df,
    "theta_pi",
    "Theta Pi (π)",
    f"Genetic Diversity Theta Pi (100 kb) - {snakemake.wildcards.sample}",
    snakemake.output["plot_pi"],
    ["#2ca02c", "#98df8a"]
)
make_manhattan(
    win_df,
    "snp_density_per_kb",
    "SNP Density (SNPs / callable kb)",
    f"SNP Density (100 kb) - {snakemake.wildcards.sample}",
    snakemake.output["plot_snp"],
    ["#d95f02", "#fc8d62"]
)