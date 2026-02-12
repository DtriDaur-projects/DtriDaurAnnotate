
localrules: download_omamer_db
rule download_omamer_db:
    output:
        "results/qc/omark/LUCA.h5"
    params:
        omamer = config.get("OMAMER_DB")
    shell:
        """
        wget -O {output} {params.omamer}
        """

rule omamer:
    input:
        fa = rules.add_mito_cds_pep_to_filtered_braker.output.aa,
        db = rules.download_omamer_db.output
    output:
        o = "results/qc/omark/{species}.omamer"
    resources:
        runtime=60,
        mem_mb=24000,
        cpus_per_task=1
    singularity:
        config.get("OMARK_CONTAINER")
    shell:
        """
        omamer search --db  {input.db} --query {input.fa} --out {output.o}
        """

rule make_omark_splicefile:
    input:
        gtf = rules.add_mito_cds_pep_to_filtered_braker.output.gtf,
    output:
        splice = "results/qc/omark/{species}.splice"
    conda:
        "../envs/egdb.yaml"
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1
    script:
        "../scripts/qc/omark/make_omark_splicefile.R"


rule omark_daur:
    """
    Run omark on daur assembly - this is a semi hacky approach to ensure that one omark run happens at a time
    this is easier to do than the dummy rule approach i took for earlgrey and is fine since this runs quickly, unlike
    the earlgrey rule which i want to prioritize running both species at the same time
    """
    input:
        fa = expand(rules.add_mito_cds_pep_to_filtered_braker.output.aa,species="daur"),
        db = rules.download_omamer_db.output,
        omamer = expand(rules.omamer.output.o,species="daur"),
        splice = expand(rules.make_omark_splicefile.output.splice,species="daur")
    output:
        odir = directory("results/qc/omark/daur")
    resources:
        runtime=60,
        mem_mb=24000,
        cpus_per_task=1
    singularity:
        config.get("OMARK_CONTAINER")
    log:
        "results/logs/omark/daur.log"
    shell:
        """
        mkdir {output.odir} &&

        omark -f {input.omamer} -d {input.db} -o {output.odir} -i {input.splice} -v &> {log}
        """

use rule omark_daur as omark_dtri with:
    input:
        daur = rules.omark_daur.output, # only 1 omark job can run at once bc of db locking, so enforce daur first
        fa = expand(rules.add_mito_cds_pep_to_filtered_braker.output.aa,species="dtri"),
        db = rules.download_omamer_db.output,
        omamer = expand(rules.omamer.output.o,species="dtri"),
        splice = expand(rules.make_omark_splicefile.output.splice,species="dtri")
    log:
        "results/logs/omark/dtri.log"
    output:
        odir = directory("results/qc/omark/dtri")

rule collect_omark_results:
    input:
        expand("results/qc/omark/{species}/",species=SP),
        #expand("results/qc/intergenic_transcription/{species}_{tissue}_{rep}.bw",species=["dtri","daur"],tissue=["testis","ovary"],rep=["rep1","rep2"]),
