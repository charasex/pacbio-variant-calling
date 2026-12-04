rule nanoplot:
    input:
        fastq=lambda wildcards: samples.loc[wildcards.sample, "fastq"]
    output:
        temp("{wdir}/{sample}/nanoplot/{sample}_NanoStats.txt"),
        temp("{wdir}/{sample}/nanoplot/{sample}_LengthvsQualityScatterPlot_dot.html"),
        temp("{wdir}/{sample}/nanoplot/{sample}_LengthvsQualityScatterPlot_kde.html"),
        "{wdir}/{sample}/nanoplot/{sample}_NanoPlot-report.html",
        temp("{wdir}/{sample}/nanoplot/{sample}_Non_weightedHistogramReadlength.html"),
        temp("{wdir}/{sample}/nanoplot/{sample}_Non_weightedLogTransformed_HistogramReadlength.html"),
        temp("{wdir}/{sample}/nanoplot/{sample}_WeightedHistogramReadlength.html"),
        temp("{wdir}/{sample}/nanoplot/{sample}_WeightedLogTransformed_HistogramReadlength.html"),
        temp("{wdir}/{sample}/nanoplot/{sample}_Yield_By_Length.html")
    threads: 8
    conda:
        "../envs/nanoplot.yaml"
    log:
        "{wdir}/{sample}/logs/{sample}_nanoplot.log"
    benchmark:
        "{wdir}/{sample}/benchmarks/{sample}_nanoplot.tsv"
    shell:
        """
        NanoPlot --fastq {input.fastq} -t {threads} --tsv_stats \
        --outdir {wildcards.wdir}/{wildcards.sample}/nanoplot/ \
        --prefix '{wildcards.sample}_' --N50 --no_static --verbose \
        --title {wildcards.sample} &> {log}
        """