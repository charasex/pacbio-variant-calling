rule final_dashboard:
    input:
        nanoplot_stats="{wdir}/{sample}/nanoplot/{sample}_NanoStats.txt",
        mapping_summaries=expand("{wdir}/{sample}/mapping_QC/{genome}_mapping_summary.tsv", genome=haplotypes, allow_missing=True),
        mosdepth_summaries=expand("{wdir}/{sample}/mapping_QC/{genome}_mosdepth.mosdepth.summary.txt", genome=haplotypes, allow_missing=True),
        mq_cov_plots=expand("{wdir}/{sample}/mapping_QC/{genome}_mq_cov_manhattan.html", genome=haplotypes, allow_missing=True),
        genmap_beds=expand("{wdir}/genome/{genome}_genmap_mappability.bed", genome=haplotypes, allow_missing=True),
        poly_chr="{wdir}/{sample}/polymorphism/{primary}_polymorphism_per_chr.tsv",
        poly_sample="{wdir}/{sample}/polymorphism/{primary}_polymorphism_per_sample.tsv",
        plot_pi="{wdir}/{sample}/polymorphism/{primary}_theta_pi_manhattan.html",
        plot_snp="{wdir}/{sample}/polymorphism/{primary}_snp_density_manhattan.html",
        roh_bed="{wdir}/{sample}/roh/{primary}_bcftools_roh.bed",
        roh_manhattan="{wdir}/{sample}/roh/{primary}_roh_over_snp_density.html",
        roh_hist="{wdir}/{sample}/roh/{primary}_roh_length_distribution.html"
    output:
        html="{wdir}/{sample}/{primary}_final_dashboard.html"
    conda:
        "../envs/analysis_viz.yaml"
    log:
        "{wdir}/{sample}/logs/{primary}_dashboard.log"
    script:
        "../scripts/build_dashboard.py"