# -----------------------------------------------------------------------------
# functional annotation
# -----------------------------------------------------------------------------

rule get_interproscan_sif:
    output:
        sif = "results/interproscan/interproscan.sif",
    resources:
        mem_mb = 32000,
        runtime = 30,
        cpus_per_task = 4,
    shell:
        """
        singularity build {output.sif} docker://interpro/interproscan:5.69-101.0
        """

rule get_interproscan_data:
    output:
        targz = "results/interproscan/interproscan-data-5.69-101.0.tar.gz",
    resources:
        runtime=60*6,
        mem_mb=16000,
        cpus_per_task=16,
    params:
        uri = "http://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.69-101.0/alt/interproscan-data-5.69-101.0.tar.gz"
    shell:
        """
        mkdir -p $(dirname {output.targz}) &&
        aria2c --max-connection-per-server={resources.cpus_per_task} --min-split-size=1M -o {output.targz} {params.uri}
        """

localrules: extract_interproscan_data
rule extract_interproscan_data:
    input:
        targz = rules.get_interproscan_data.output.targz,
    output:
        odir = directory("results/interproscan/interproscan-5.69-101.0/data"),
    shell:
        """
        cd $(dirname {input.targz}) &&
        tar -pxzf $(basename {input.targz})
        """

rule interproscan:
    """
    https://interproscan-docs.readthedocs.io/en/latest/ImprovingPerformance.html
    https://interproscan-docs.readthedocs.io/en/latest/HowToUseViaContainer.html
    """
    input:
        fa = rules.add_mito_cds_pep_to_filtered_braker.output.aa,
        sif = rules.get_interproscan_sif.output.sif,
        data = rules.extract_interproscan_data.output.odir,
        script = "workflow/scripts/annotation/interproscan.sh",
    output:
        #tsv = "results/annotation/interproscan/{species}.tsv",
        #gff = "results/annotation/interproscan/{species}.gff",
        fa = "results/interproscan/{species}/input/peptides.fa",
        tmp= directory("results/interproscan/{species}/tmp"),
        out = directory("results/interproscan/{species}/output"),
    resources:
        runtime=60*8,
        mem_mb=64000,
        cpus_per_task=64,
    threads:
        62, # recommends using 2 less than the total number of cores
    #log:
    #    err = "results/logs/interproscan/{species}.err",
    #    out = "results/logs/interproscan/{species}.out",
    #shadow: "minimal"
    #envmodules:
    #    "pcre2/10.35-gc563","java/11.0.18",
    shell:
        """
        awk '{{ gsub(/\*/,""); print }}' {input.fa} | perl -p -e "s/^>/>{wildcards.species}_/g" > {output.fa}
        mkdir -p {output.tmp} &&
        mkdir -p {output.out} &&

        singularity exec \
            -B {input.data}:/opt/interproscan/data \
            -B $(dirname {output.fa}):/input \
            -B {output.tmp}:/temp \
            -B {output.out}:/output \
            {input.sif} /bin/bash {input.script} {threads}
        """

rule collect_functional_annotation:
    input:
        expand(rules.interproscan.output,species=SP)