rule ncbi_datasets_dl_for_orthofinder:
    output:
        pep = "results/orthofinder/other_species_raw/{other_species}.pep.raw.faa",
        cds = "results/orthofinder/other_species_raw/{other_species}.cds.raw.fa",
        gtf = "results/orthofinder/other_species_raw/{other_species}.genomic.raw.gtf",
    params:
        acc = lambda wc: config.get("ANNOTATIONS_FOR_ORTHOFINDER").get(wc.other_species)
    shadow: "minimal" # critical!
    conda:
        "../envs/datasets.yaml"
    resources:
        runtime=6,
        mem_mb=12000,
        cpus_per_task=1
    shell:
        """
        datasets download genome accession {params.acc} --include protein,cds,gtf &&
        unzip ncbi_dataset.zip &&
        cp ncbi_dataset/data/{params.acc}/cds_from_genomic.fna {output.cds}
        cp ncbi_dataset/data/{params.acc}/protein.faa {output.pep}
        cp ncbi_dataset/data/{params.acc}/genomic.gtf {output.gtf}
        """

rule get_other_species_representatives_for_orthofinder:
    input:
        gtf = rules.ncbi_datasets_dl_for_orthofinder.output.gtf,
        fa = rules.ncbi_datasets_dl_for_orthofinder.output.pep,
    output:
        tsv = "results/orthofinder/representatives/{other_species}.lkup.tsv",
        faa = "results/orthofinder/representatives/{other_species}.faa"
    conda:
        "../envs/egdb.yaml"
    resources:
        runtime=6,
        mem_mb=12000,
        cpus_per_task=1
    script:
        "../scripts/orthofinder/get-longest-peptides-per-gene-ncbi-datasets.R"

rule get_representative_peptides:
    input:
        fa =rules.add_mito_cds_pep_to_filtered_braker.output.aa,
    output:
        fa = "results/orthofinder/representatives/{species}.faa",
    resources:
        runtime=20,
        mem_mb=8000,
        cpus_per_task=1,
    conda:
        "../envs/egdb.yaml"
    script:
        "../scripts/annotation/get_representative_peptides.R"

rule orthofinder:
    input:
        peps = expand(rules.get_representative_peptides.output,species=SP),
        refs = expand(rules.get_other_species_representatives_for_orthofinder.output,other_species = config.get("ANNOTATIONS_FOR_ORTHOFINDER")),
    output:
        odir = directory("results/orthofinder/orthofinder/"),
    resources:
        runtime=60*6,
        mem_mb=16000,
        cpus_per_task=64,
    singularity:
        config.get("ORTHOFINDER_CONTAINER"),
    log:
        "results/logs/orthofinder/orthofinder.log"
    shell:
        """
        rm -rf {output.odir} &&
        orthofinder -o {output.odir}/ -t {resources.cpus_per_task} -f $(dirname {input.refs[0]})/ &> {log}
        mv {output.odir}/Results_*/* {output.odir}
        """


# rule find_equivs_orthofinder:
#     """
#     get dmel orthologs for each gene for pathway analysis, etc.
#     also export an intermediate file that is a reshaped version of the orthofinder HOGs output
#     """
#     input:
#         og = rules.orthofinder.output.odir,
#     output:
#         tsv = "results/orthofinder/dmel_equivs.orthofinder.tsv.gz",
#         orthogroups = "results/orthofinder/orthogroups.tsv.gz",
#     resources:
#         runtime=10,
#         mem_mb=8000,
#         cpus_per_task=1,
#     conda:
#         "../envs/egdb.yaml"
#     script:
#         "../scripts/annotation/get_dmel_equivs.R"

# rule find_gene_lookup_table:
#     input:
#         daur = expand(rules.rename_braker_gtf.output.gtf,species="daur"),
#         dtri = expand(rules.rename_braker_gtf.output.gtf,species="dtri"),
#         og = rules.orthofinder.output.odir,
#     output:
#         tsv = "results/orthofinder/gene_lookup.tsv.gz",
#     resources:
#         runtime=10,
#         mem_mb=8000,
#         cpus_per_task=1,
#     conda:
#         "../envs/egdb.yaml"
#     script:
#         "../scripts/annotation/get_gene_lookup.R"

# rule find_dmel_equivs_easysearch:
#     input:
#         peps = expand(rules.get_representative_peptides.output.fa,species=SP),
#     output:
#         tsv = "results/dmel_equivs/dmel_equivs_easysearch.unfilt.tsv",
#         dmel = "results/dmel_equivs/dmel_fb_peps.fa",
#     resources:
#         runtime=20,
#         mem_mb=16000,
#         cpus_per_task=12,
#     threads: 12
#     singularity:
#         config.get("MMSEQS2_CONTAINER")
#     params:
#         dmel = config.get("DMEL_FLYBASE_PEPTIDES"),
#     shell:
#         """
#         wget -O- {params.dmel} | gunzip -c > {output.dmel}
#         mmseqs easy-search {input.peps} \
#             {output.dmel} \
#             {output.tsv} \
#             $(dirname {output.tsv})/tmp \
#             --format-mode 4 \
#             --format-output query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,tlen,tcov \
#             --threads {threads}
#         """

# rule find_best_dmel_equivs_easysearch:
#     input:
#         tsv = rules.find_dmel_equivs_easysearch.output.tsv,
#         daur =expand(rules.get_representative_peptides.output.fa,species="daur"),
#         dtri =expand(rules.get_representative_peptides.output.fa,species="dtri"),
#     output:
#         tsv = "results/dmel_equivs/dmel_equivs_easysearch.best.tsv.gz",
#         daur_dmel_equivs = "results/dmel_equivs/daur_representative_with_dmel_equivs.fa",
#         dtri_dmel_equivs = "results/dmel_equivs/dtri_representative_with_dmel_equivs.fa",
#     resources:
#         runtime=10,
#         mem_mb=8000,
#         cpus_per_task=1,
#     conda:
#         "../envs/egdb.yaml"
#     script:
#         "../scripts/annotation/find_best_dmel_equivs_easysearch.R"


rule collect_orthology:
    input:
        expand(rules.orthofinder.output,species=SP),