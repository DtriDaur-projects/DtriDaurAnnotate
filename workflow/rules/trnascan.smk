
# -----------------------------------------------------------------------------
# Annotation of tRNAs
# -----------------------------------------------------------------------------
rule trnascan:
    input:
        fa = lambda wc: config.get("SOFTMASKED_GENOMES").get(wc.species)
    output:
        res = "results/trnascan/{species}.results.txt",
        stats = "results/trnascan/{species}.stats.txt"
    resources:
        runtime=60,
        mem_mb=20000,
        cpus_per_task=1
    singularity:
        config.get("TRNASCAN_CONTAINER")
    shell:
        """
        tRNAscan-SE -E -o {output.res} -m {output.stats} {input.fa}
        """

localrules: trnascan_to_bed
rule trnascan_to_bed:
    input:
        rules.trnascan.output.res
    output:
        "results/trnascan/{species}.trna.bed",
    shell:
        """
        tail -n +4 {input} | cut -f 1,3,4,5,9 | \
            awk '{{OFS="\t"; if ($2<$3) {{print $1,$2,$3,$4,$5,"+"}} else {{print $1,$3,$2,$4,$5,"-"}}}}' | \
            awk -v OFS="\t" '$1=$1' > {output}
        """

rule extract_trna_fasta:
    input:
        bed = rules.trnascan_to_bed.output,
        fa = lambda wc: config.get("SOFTMASKED_GENOMES").get(wc.species)
    output:
        fa ="results/trnascan/{species}.trna.fasta",
    resources:
        runtime=10,
        mem_mb=10000,
        cpus_per_task=1
    singularity:
        config.get("BEDTOOLS_CONTAINER")
    shell:
        """
        bedtools getfasta -s -fi {input.fa} -fo {output.fa} -bed {input.bed}
        """

rule make_trna_lookup:
    input:
        daur = "results/trnascan/daur.trna.bed",
        dtri = "results/trnascan/dtri.trna.bed",
        daur_fa = "results/trnascan/daur.trna.fasta",
        dtri_fa = "results/trnascan/dtri.trna.fasta",
    output:
        tsv = "results/trnascan/trna_lookup.tsv.gz",
        daur_fa = "results/trnascan/daur.trna.renamed.fasta",
        dtri_fa = "results/trnascan/dtri.trna.renamed.fasta",
        daur_gtf = "results/trnascan/daur.trna.renamed.gtf",
        dtri_gtf = "results/trnascan/dtri.trna.renamed.gtf",
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1,
    conda:
        "../envs/egdb.yaml"
    script:
        "../scripts/trnascan/make_trna_lookup.R"


rule collect_trna_res:
    input:
        rules.make_trna_lookup.output