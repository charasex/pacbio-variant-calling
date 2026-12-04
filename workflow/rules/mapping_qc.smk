"""
Alignment-level QC.

These rules only need a sorted BAM and its index, so they run in both input modes:
after mapping (rules/mapping.smk).
Their outputs feed rule final_report, which reads
"""

rule samtools_stats:
    # stat
    input:
        bam="{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam",
        bai="{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam.bai"
    output:
        "{wdir}/{sample}/mapping_QC/{genome}_minimap2_stats.txt"
    conda:
        "../envs/samtools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_samtools_stats.log"
    shell:
        "samtools stats {input.bam} > {output} 2> {log}"

rule samtools_coverage:
    # coverage of each contig/chromosome
    input:
        bam="{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam",
        bai="{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam.bai"
    output:
        "{wdir}/{sample}/mapping_QC/{genome}_minimap2_coverage.tsv"
    conda:
        "../envs/samtools.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_samtools_coverage.log"
    shell:
        "samtools coverage {input.bam} -o {output} 2> {log}"

rule mosdepth_summary:
    input:
        bam="{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam",
        bai="{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam.bai"
    output:
        dist="{wdir}/{sample}/mapping_QC/{genome}_mosdepth.mosdepth.global.dist.txt",
        summary="{wdir}/{sample}/mapping_QC/{genome}_mosdepth.mosdepth.summary.txt",
        coverage_windows="{wdir}/{sample}/mapping_QC/{genome}_mosdepth.regions.bed.gz",
        coverage_windows_idx="{wdir}/{sample}/mapping_QC/{genome}_mosdepth.regions.bed.gz.csi",
        quantized="{wdir}/{sample}/mapping_QC/{genome}_mosdepth.quantized.bed.gz",
        callable_bed="{wdir}/{sample}/mapping_QC/{genome}_callable_regions.bed.gz"
    conda:
        "../envs/mosdepth.yaml"
    threads: 8
    log:
        "{wdir}/{sample}/logs/{genome}_mosdepth.log"
    benchmark:
        "{wdir}/{sample}/benchmarks/{genome}_mosdepth_summary.tsv"
    params:
        mosdepth_windows_size=config["mosdepth_windows_size"],
        prefix="{wdir}/{sample}/mapping_QC/{genome}_mosdepth",
        minMQ=config["minMapQ"],
        min_dp=config["DP"],
        max_dp=config.get("max_dp", 100)
    shell:
        """
        (
        export MOSDEPTH_Q0=LOW_COV
        export MOSDEPTH_Q1=CALLABLE
        export MOSDEPTH_Q2=HIGH_COV

        mosdepth --no-per-base \
            -t {threads} \
            -Q {params.minMQ} \
            --by {params.mosdepth_windows_size} \
            --quantize 0:{params.min_dp}:{params.max_dp}: \
            {params.prefix} \
            {input.bam}

        zgrep -w "CALLABLE" {output.quantized} | cut -f1-3 | gzip -c > {output.callable_bed}
        ) 2> {log}
        """

rule mapping_summary_and_plots:
    input:
        bam="{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam",
        bai="{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam.bai",
        regions="{wdir}/{sample}/mapping_QC/{genome}_mosdepth.regions.bed.gz",
        fai="{wdir}/genome/{genome}.fasta.fai"
    output:
        summary="{wdir}/{sample}/mapping_QC/{genome}_mapping_summary.tsv",
        win_tsv="{wdir}/{sample}/mapping_QC/{genome}_mq_cov_100kb.tsv",
        plot="{wdir}/{sample}/mapping_QC/{genome}_mq_cov_manhattan.html"
    params:
        window_size=config["window_size"],
        min_chr_len=config["min_chr_len"]
    conda:
        "../envs/analysis_viz.yaml"
    log:
        "{wdir}/{sample}/logs/{genome}_mapping_plots.log"
    script:
        "../scripts/mapping_qc_plots.py"