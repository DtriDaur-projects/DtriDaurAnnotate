
rule fastqc:
    input:
        r1=lambda wc: config["TOTAL_RNASEQ"].get(wc.species).get(wc.sample).get("r1"),
        r2=lambda wc: config["TOTAL_RNASEQ"].get(wc.species).get(wc.sample).get("r2")
    output:
        odir=directory("results/fastqc/{species}_{sample}/"),
        #html="results/qc/fastqc/{species}_{sample}_fastqc.html",
        #zip="results/qc/fastqc/{species}_{sample}_fastqc.zip" # the suffix _fastqc.zip is necessary for multiqc to find the file. If not using multiqc, you are free to choose an arbitrary filename
    params:
        extra = ""
    log:
        "results/logs/fastqc/{species}_{sample}.log"
    threads:
        8
    resources:
        runtime=60,
        mem_mb=20000,
        cpus_per_task=8
    singularity:
        config.get("FASTQC_CONTAINER")
    shell:
        """
        mkdir -p {output.odir}
        fastqc -t {threads} -o {output.odir} {params.extra} {input.r1} {input.r2} &> {log}
        """

rule fastp_trim_rnaseq:
    """
    We trimmed reads from the fastqs for each library with fastp
    """
    input:
        r1=lambda wc: config["TOTAL_RNASEQ"].get(wc.species).get(wc.sample).get("r1"),
        r2=lambda wc: config["TOTAL_RNASEQ"].get(wc.species).get(wc.sample).get("r2")
    output:
        r1 = "results/reads/total_rnaseq_fastp/{species}_{sample}_1.fq.gz",
        r2 = "results/reads/total_rnaseq_fastp/{species}_{sample}_2.fq.gz",
        html = "results/reads/total_rnaseq_fastp/{species}_{sample}_fastp.html",
        json = "results/reads/total_rnaseq_fastp/{species}_{sample}_fastp.json"
    threads:
        12
    resources:
        runtime=60,
        mem_mb=20000,
        cpus_per_task=12
    singularity:
        config.get("FASTP_CONTAINER")
    shell:
        """
        fastp --in1 {input.r1} --in2 {input.r2} \
        --out1 {output.r1} --out2 {output.r2} \
        -j {output.json} -h {output.html} \
        -w {threads} -R {wildcards.species}_{wildcards.sample}_fastp
        """

rule collect_read_prep:
    input:
        expand(rules.fastqc.output,species="daur",sample=config.get("TOTAL_RNASEQ").get("daur")),
        expand(rules.fastqc.output,species="dtri",sample=config.get("TOTAL_RNASEQ").get("dtri")),
        expand(rules.fastp_trim_rnaseq.output,species="daur",sample=config.get("TOTAL_RNASEQ").get("daur")),
        expand(rules.fastp_trim_rnaseq.output,species="dtri",sample=config.get("TOTAL_RNASEQ").get("dtri")),