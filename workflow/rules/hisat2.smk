rule annotation_hisat2_index:
    input:
        g = lambda wc: config.get("SOFTMASKED_GENOMES").get(wc.species)
    output:
        odir = directory("results/hisat2_index/{species}"),
    resources:
        runtime=10,
        mem_mb=12000,
        cpus_per_task=64,
    singularity:
        config.get("HISAT2_CONTAINER")
    log:
        err = "results/logs/hisat2_index/{species}.err",
        out = "results/logs/hisat2_index/{species}.out"
    threads: 64
    shell:
        """
        mkdir -p {output.odir} &&
        hisat2-build -p {threads} {input.g} {output.odir}/idx > {log.out} 2> {log.err}
        """

rule annotation_align_rnaseq_hisat2:
    input:
        r1 = rules.fastp_trim_rnaseq.output.r1,
        r2 = rules.fastp_trim_rnaseq.output.r2,
        idx = rules.annotation_hisat2_index.output.odir,
    output:
        sam = temp("results/hisat2_align/{species}_{sample}.sam"),
    resources:
        runtime=180,
        mem_mb=24000,
        cpus_per_task=64,
    singularity:
        config.get("HISAT2_CONTAINER")
    log:
        err = "results/logs/hisat2_align/{species}_{sample}.err",
        out = "results/logs/hisat2_align/{species}_{sample}.out"
    shell:
        """
        hisat2 -x {input.idx}/idx \
            -1 {input.r1} -2 {input.r2} \
            --max-intronlen 1500000 \
            --dta -p {resources.cpus_per_task} \
            -S {output.sam} \
            1> {log.out} 2> {log.err}
        """

rule annotation_sort_rnaseq_hisat2:
    input:
        sam = rules.annotation_align_rnaseq_hisat2.output.sam,
    output:
        bam = "results/hisat2_align/{species}_{sample}.bam",
        bai = "results/hisat2_align/{species}_{sample}.bam.bai",
    resources:
        runtime=60,
        mem_mb=128000,
        cpus_per_task=64,
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    shell:
        """
        samtools sort -@ {resources.cpus_per_task} -o {output.bam} {input.sam} &&
        samtools index {output.bam}
        """

rule collect_rnaseq_alignment:
    input:
        expand(rules.annotation_sort_rnaseq_hisat2.output,species="daur",sample=config.get("TOTAL_RNASEQ").get("daur")),
        expand(rules.annotation_sort_rnaseq_hisat2.output,species="dtri",sample=config.get("TOTAL_RNASEQ").get("dtri")),
