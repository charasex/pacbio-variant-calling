import os
import pandas as pd

sample = snakemake.wildcards.sample
primary = snakemake.wildcards.primary

# Load mapping summary tables
mapping_dfs = [pd.read_csv(file_path, sep="\t") for file_path in snakemake.input["mapping_summaries"]]
mapping_table = pd.concat(mapping_dfs, ignore_index=True).to_html(index=False, classes="table")

# Load and filter mosdepth total coverage summaries
mosdepth_dfs = []
for file_path in snakemake.input["mosdepth_summaries"]:
    haplotype = os.path.basename(file_path).split("_mosdepth")[0]
    df = pd.read_csv(file_path, sep="\t")
    total_df = df[df["chrom"] == "total"].copy()
    total_df.insert(0, "haplotype", haplotype)
    mosdepth_dfs.append(total_df)
mosdepth_table = pd.concat(mosdepth_dfs, ignore_index=True).to_html(index=False, classes="table")

# Load polymorphism summary tables
poly_sample_html = pd.read_csv(snakemake.input["poly_sample"], sep="\t").to_html(index=False, classes="table")
poly_chr_html = pd.read_csv(snakemake.input["poly_chr"], sep="\t").to_html(index=False, classes="table")

# Load and summarize Runs of Homozygosity (ROH) segments
roh_df = pd.read_csv(
    snakemake.input["roh_bed"],
    sep="\t",
    header=None,
    names=["chrom", "start", "end", "length", "quality"]
)
roh_summary = pd.DataFrame([{
    "n_roh_segments": len(roh_df),
    "total_roh_bp": int(roh_df["length"].sum()) if len(roh_df) else 0,
    "mean_roh_length_kb": round(roh_df["length"].mean() / 1000.0, 2) if len(roh_df) else 0,
    "max_roh_length_kb": round(roh_df["length"].max() / 1000.0, 2) if len(roh_df) else 0,
    "mean_hmm_quality": round(roh_df["quality"].mean(), 2) if len(roh_df) else 0
}]).to_html(index=False, classes="table")


def read_body(html_path):
    """Extract the inner content of an HTML <body> tag."""
    with open(html_path, "r", encoding="utf-8") as file_handle:
        content = file_handle.read()
    start = content.find("<body>")
    end = content.find("</body>")
    return content[start + 6:end] if (start != -1 and end != -1) else content


# Extract embedded plot HTML blocks
mq_cov_blocks = "\n".join(read_body(path) for path in snakemake.input["mq_cov_plots"])
pi_block = read_body(snakemake.input["plot_pi"])
snp_block = read_body(snakemake.input["plot_snp"])
roh_manhattan_block = read_body(snakemake.input["roh_manhattan"])
roh_hist_block = read_body(snakemake.input["roh_hist"])

html_template = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<title>Genomic Dashboard - {sample} ({primary})</title>
<style>
  body {{ font-family: Arial, sans-serif; margin: 25px; background: #f8fafc; color: #1e293b; }}
  h1 {{ color: #0f172a; border-bottom: 3px solid #2563eb; padding-bottom: 8px; }}
  h2 {{ color: #1d4ed8; margin-top: 35px; border-left: 4px solid #2563eb; padding-left: 10px; }}
  .card {{ background: #ffffff; padding: 20px; border-radius: 8px; box-shadow: 0 1px 4px rgba(0,0,0,0.08); margin-bottom: 20px; }}
  .table {{ border-collapse: collapse; width: 100%; margin: 12px 0; font-size: 14px; }}
  .table th, .table td {{ border: 1px solid #cbd5e1; padding: 8px 10px; text-align: left; }}
  .table th {{ background-color: #e2e8f0; }}
</style>
</head>
<body>
<h1>Long-Read Analysis Dashboard — Sample: {sample} (Reference: {primary})</h1>

<h2>1. Mapping & Coverage (hap1 / hap2)</h2>
<div class="card">
  <h3>Alignment Statistics (Unique, Multi-mapped, Unmapped)</h3>
  {mapping_table}
  <h3>Global mosdepth Summary</h3>
  {mosdepth_table}
  {mq_cov_blocks}
</div>

<h2>2. Polymorphism & Genetic Diversity ({primary})</h2>
<div class="card">
  <h3>Summary per Sample</h3>
  {poly_sample_html}
  <h3>Summary per Chromosome</h3>
  {poly_chr_html}
  {pi_block}
  {snp_block}
</div>

<h2>3. Runs of Homozygosity — ROH ({primary})</h2>
<div class="card">
  <h3>ROH Segments Summary (bcftools roh)</h3>
  {roh_summary}
  {roh_manhattan_block}
  {roh_hist_block}
</div>

</body>
</html>
"""

with open(snakemake.output["html"], "w", encoding="utf-8") as out_file:
    out_file.write(html_template)