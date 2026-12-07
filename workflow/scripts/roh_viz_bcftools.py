import os
import sys
import gzip
import traceback
from collections import defaultdict
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

if getattr(snakemake, "log", None):
    sys.stderr = open(snakemake.log[0], "w")


def open_maybe_gzip(path):
    """Ouvre un fichier texte qu'il soit compressé (.gz) ou non."""
    with open(path, "rb") as test_fh:
        is_gz = test_fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if is_gz else open(path, "r")


def parse_bcftools_roh_full(roh_path, min_len=0, min_qual=0.0):
    """
    Extrait à la fois les états site par site (ST) et les régions (RG)
    depuis la sortie complète de bcftools roh (comme roh-viz).
    """
    st_by_chrom = defaultdict(list)
    rg_records = []

    if not os.path.exists(roh_path) or os.path.getsize(roh_path) == 0:
        return st_by_chrom, pd.DataFrame(columns=["chrom", "start", "end", "length", "qual"])

    with open_maybe_gzip(roh_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            rec_type = parts[0]

            # Format ST: ST | Sample | Chrom | Pos | State (0 ou 1) | Quality
            if rec_type == "ST" and len(parts) >= 5:
                chrom = parts[2]
                pos = int(parts[3])
                state = int(parts[4])
                st_by_chrom[chrom].append((pos, state))

            # Format RG: RG | Sample | Chrom | Start | End | Length | Markers | Quality
            elif rec_type == "RG" and len(parts) >= 8:
                chrom = parts[2]
                start = int(parts[3])
                end = int(parts[4])
                length = int(parts[5])
                qual = float(parts[7])
                if length >= min_len and qual >= min_qual:
                    rg_records.append((chrom, start, end, length, qual))

    rg_df = pd.DataFrame(rg_records, columns=["chrom", "start", "end", "length", "qual"])
    return st_by_chrom, rg_df


def downsample_states(points, max_points=15000):
    """
    Conserve 100 % des transitions d'état (0->1 et 1->0) et sous-échantillonne
    uniquement les longs plateaux pour garder un HTML fluide dans le navigateur.
    """
    if len(points) <= max_points:
        return points

    step = max(1, len(points) // max_points)
    kept = []
    prev_state = None
    for idx, (pos, state) in enumerate(points):
        if idx == 0 or idx == len(points) - 1 or state != prev_state or (idx % step == 0):
            kept.append((pos, state))
        prev_state = state
    return kept


try:
    min_chr_len = int(getattr(snakemake.params, "min_contig_len", 5000000))
    min_roh_len = int(getattr(snakemake.params, "min_roh_len", 100000))
    min_roh_qual = float(getattr(snakemake.params, "min_roh_qual", 30.0))

    sample_name = getattr(snakemake.wildcards, "sample", "")
    primary_name = getattr(snakemake.wildcards, "primary", "")

    # 1. Lecture des états ST et régions RG de bcftools roh
    st_by_chrom, roh_df = parse_bcftools_roh_full(
        snakemake.input.roh,
        min_len=min_roh_len,
        min_qual=min_roh_qual
    )

    # 2. Lecture de la profondeur mosdepth (chrom, start, end, dp)
    dp_df = pd.read_csv(
        snakemake.input.mosdepth_bed,
        sep="\t",
        names=["chrom", "start", "end", "dp"]
    )

    # Sélection des principaux chromosomes/contigs (max 25)
    chrom_sizes = dp_df.groupby("chrom")["end"].max().sort_values(ascending=False)
    main_chroms = chrom_sizes[chrom_sizes >= min_chr_len].head(25).index.tolist()
    if not main_chroms:
        main_chroms = chrom_sizes.head(10).index.tolist()

    dp_df = dp_df[dp_df["chrom"].isin(main_chroms)]

    n_rows = max(1, len(main_chroms))
    v_space = min(0.03, 0.5 / max(1, n_rows - 1)) if n_rows > 1 else 0.02

    fig = make_subplots(
        rows=n_rows,
        cols=1,
        subplot_titles=main_chroms if main_chroms else ["No data"],
        vertical_spacing=v_space,
        specs=[[{"secondary_y": True}] for _ in range(n_rows)]
    )

    for idx, chrom in enumerate(main_chroms, start=1):
        # A. Courbe de profondeur mosdepth (Axe Y droit, gris)
        sub_dp = dp_df[dp_df["chrom"] == chrom]
        mid_pos = (sub_dp["start"] + sub_dp["end"]) / 2
        fig.add_trace(
            go.Scatter(
                x=mid_pos,
                y=sub_dp["dp"],
                mode="lines",
                name="Depth (DP)",
                line=dict(width=0.9, color="rgba(120,120,120,0.45)"),
                showlegend=(idx == 1)
            ),
            row=idx, col=1, secondary_y=True
        )

        # B. États site par site ST de bcftools roh (Axe Y gauche, points/marches bleus comme roh-viz)
        pts = downsample_states(st_by_chrom.get(chrom, []), max_points=15000)
        if pts:
            st_x, st_y = zip(*pts)
            fig.add_trace(
                go.Scatter(
                    x=st_x,
                    y=st_y,
                    mode="markers",
                    name="HMM State (ST: 1=ROH, 0=Het)",
                    marker=dict(size=2.5, color="#1f77b4", opacity=0.75),
                    showlegend=(idx == 1)
                ),
                row=idx, col=1, secondary_y=False
            )

        # C. Régions RG détectées (bandes rouges verticales comme roh-viz)
        for _, row in roh_df[roh_df["chrom"] == chrom].iterrows():
            fig.add_vrect(
                x0=row["start"],
                x1=row["end"],
                fillcolor="red",
                opacity=0.25,
                line_width=0,
                row=idx, col=1
            )

        fig.update_yaxes(
            title_text="ROH State",
            range=[-0.1, 1.15],
            tickvals=[0, 1],
            row=idx, col=1, secondary_y=False
        )
        fig.update_yaxes(
            title_text="DP",
            row=idx, col=1, secondary_y=True, showgrid=False
        )

    suffix = f"{sample_name} ({primary_name})" if primary_name else sample_name
    fig.update_layout(
        height=240 * n_rows,
        title=f"bcftools roh (ST & RG) + Coverage (DP) — {suffix}".strip(" —"),
        template="plotly_white"
    )

    fig.write_html(snakemake.output.roh_plot)

except Exception:
    traceback.print_exc()
    sys.exit(1)