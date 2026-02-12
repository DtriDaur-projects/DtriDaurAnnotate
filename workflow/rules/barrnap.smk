
# -----------------------------------------------------------------------------
# Annotation of rRNAs
# -----------------------------------------------------------------------------

rule barrnap:
    input:
        fa = lambda wc: config.get("SOFTMASKED_GENOMES").get(wc.species)
    output:
        gff = "results/barrnap/{species}.rrna.gff",
        fa = "results/barrnap/{species}.rrna.fa",
    resources:
        runtime=20,
        mem_mb=16000,
        cpus_per_task=12
    singularity:
        config.get("BARRNAP_CONTAINER")
    shell:
        """
        barrnap --threads {resources.cpus_per_task} --kingdom euk --outseq {output.fa} {input} > {output.gff}
        """

rule make_rrna_lookup:
    """
    make a lookup table for rRNA sequences to equate them between species, additionally rename the sequences
    to be in accordance with panSNspec
    """
    input:
        daur = "results/barrnap/daur.rrna.gff",
        dtri = "results/barrnap/dtri.rrna.gff",
        daur_fa = "results/barrnap/daur.rrna.fa",
        dtri_fa = "results/barrnap/dtri.rrna.fa",
    output:
        tsv = "results/barrnap/rrna_lookup.tsv.gz",
        daur_fa = "results/barrnap/daur.rrna.renamed.fa",
        dtri_fa = "results/barrnap/dtri.rrna.renamed.fa",
        daur_gtf = "results/barrnap/daur.rrna.renamed.gtf",
        dtri_gtf = "results/barrnap/dtri.rrna.renamed.gtf",
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1,
    conda:
        "../envs/egdb.yaml"
    script:
        "../scripts/barrnap/make_rrna_lookup.R"

rule collect_rrna_res:
    input:
        rules.make_rrna_lookup.output