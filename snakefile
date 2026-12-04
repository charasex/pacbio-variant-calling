import os
import re
import pandas as pd
from snakemake.exceptions import WorkflowError

configfile: "config/config.yaml"

# Import et validation des échantillons
samples = pd.read_csv(config["samples"], sep="\t", dtype=str).fillna("")
if "fastq" not in samples.columns:
    raise WorkflowError("the column 'fastq' is missing from config/samples.tsv")

samples = samples.set_index("sample_name", drop=False).sort_index()


genomes = sorted(set(samples["genome"]))
if len(genomes) != 1:
    raise WorkflowError(f"all samples must have the same reference genome.")
genome_name = genomes[0]

wdir = os.path.join(config["datadir"], genome_name)
individuals = sorted(set(samples["sample_name"]))

# def haplotype 
haplotypes = ["hap1", "hap2"]
primary_haplotype = config["primary_haplotype"]


localrules: all

rule all:
    input:
        # 1. QC of reads
        expand("{wdir}/{sample}/nanoplot/{sample}_NanoPlot-report.html", wdir=wdir, sample=individuals),
        # 2. Bam alignements and index for hap1 AND hap2
        expand("{wdir}/{sample}/bam/{genome}_minimap2_sorted.bam.bai", wdir=wdir, sample=individuals, genome=haplotypes),
        # 3. QC mapping + Coverage + callable regions + plot MQ/COV (100kb)
        expand("{wdir}/{sample}/mapping_QC/{genome}_minimap2_stats.txt", wdir=wdir, sample=individuals, genome=haplotypes),
        expand("{wdir}/{sample}/mapping_QC/{genome}_minimap2_coverage.tsv", wdir=wdir, sample=individuals, genome=haplotypes),
        expand("{wdir}/{sample}/mapping_QC/{genome}_mapping_summary.tsv", wdir=wdir, sample=individuals, genome=haplotypes),
        expand("{wdir}/{sample}/mapping_QC/{genome}_mq_cov_manhattan.html", wdir=wdir, sample=individuals, genome=haplotypes),
        expand("{wdir}/{sample}/mapping_QC/{genome}_mosdepth.mosdepth.summary.txt", wdir=wdir, sample=individuals, genome=haplotypes),
        expand("{wdir}/{sample}/mapping_QC/{genome}_mosdepth.regions.bed.gz", wdir=wdir, sample=individuals, genome=haplotypes),
        expand("{wdir}/{sample}/mapping_QC/{genome}_callable_regions.bed.gz", wdir=wdir, sample=individuals, genome=haplotypes),
        # 4. GENMAP 
        expand("{wdir}/genome/{genome}_genmap_mappability.bed", wdir=wdir, genome=haplotypes),
        # 5. Variant calling  and polymorphism (tables + manhattan plots 100kb)
        expand("{wdir}/{sample}/mpileup/{primary}_bcftools.vcf.gz", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/mpileup/{primary}_bcftools.vcf.gz.csi", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/mpileup/{primary}_bcftools_allsites.vcf.gz", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/mpileup/{primary}_bcftools_allsites.vcf.gz.csi", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/polymorphism/{primary}_polymorphism_per_chr.tsv", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/polymorphism/{primary}_polymorphism_per_sample.tsv", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/polymorphism/{primary}_theta_pi_manhattan.html", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/polymorphism/{primary}_snp_density_manhattan.html", wdir=wdir, sample=individuals, primary=primary_haplotype),
        # 6. ROH detection 
        expand("{wdir}/{sample}/roh/{primary}_roh_viz.html", wdir=wdir, sample=individuals, primary=primary_haplotype),
        #expand("{wdir}/{sample}/roh/{primary}_het_windows.tsv", wdir=wdir, sample=individuals, primary=primary_haplotype),
        #expand("{wdir}/{sample}/roh/{primary}_roh_results.bed", wdir=wdir, sample=individuals, primary=primary_haplotype),
        #expand("{wdir}/{sample}/roh/{primary}_roh_plot_without_bcftools.html", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/roh/{primary}_roh_plot.html", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/roh/{primary}_bcftools_roh_full.txt.gz", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/roh/{primary}_bcftools_roh_RG.txt", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/roh/{primary}_bcftools_roh.bed", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/roh/{primary}_roh_over_snp_density.html", wdir=wdir, sample=individuals, primary=primary_haplotype),
        expand("{wdir}/{sample}/roh/{primary}_roh_length_distribution.html", wdir=wdir, sample=individuals, primary=primary_haplotype),
        # 7. Dashboard HTML final (nouveau)
        expand("{wdir}/{sample}/{primary}_final_dashboard.html", wdir=wdir, sample=individuals, primary=primary_haplotype)
        
        

include: "workflow/rules/data_qc.smk"
include: "workflow/rules/mapping.smk"
include: "workflow/rules/mapping_qc.smk"
include: "workflow/rules/mappability.smk"
include: "workflow/rules/variant-calling.smk"
include: "workflow/rules/polymorphism.smk"
include: "workflow/rules/roh.smk"
include: "workflow/rules/dashboard.smk"
