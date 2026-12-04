rule genmap_index:
    input:
        ref="{wdir}/genome/{genome}.fasta"
    output:
        idx_dir=directory("{wdir}/genome/{genome}_genmap_index")
    conda:
        "../envs/genmap.yaml"
    log:
        "{wdir}/logs/{genome}_genmap_index.log"
    shell:
        """
        genmap index -F {input.ref} -I {output.idx_dir} &> {log}
        """

rule genmap_map:
    input:
        ref="{wdir}/genome/{genome}.fasta",
        idx_dir="{wdir}/genome/{genome}_genmap_index"
    output:
        bedgraph=temp("{wdir}/genome/{genome}_genmap_tmp/{genome}.genmap.bedgraph"),
        bed="{wdir}/genome/{genome}_genmap_mappability.bed"
    params:
        k=config.get("genmap_k", 100),
        e=config.get("genmap_e", 2),
        out_dir="{wdir}/genome/{genome}_genmap_tmp"
    threads: 10
    conda:
        "../envs/genmap.yaml"
    log:
        "{wdir}/logs/{genome}_genmap_map.log"
    shell:
        """
        (
        mkdir -p {params.out_dir}
        genmap map -K {params.k} -E {params.e} \
            -I {input.idx_dir} \
            -O {params.out_dir} \
            -bg -T {threads}
        awk 'BEGIN{{OFS="\\t"}} {{print $1, $2, $3, $4}}' {output.bedgraph} > {output.bed}
        ) &> {log}
        """