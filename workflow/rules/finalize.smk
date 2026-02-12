# --------------------------------------------------------------------------------------------
# table of all genes
# --------------------------------------------------------------------------------------------

rule all_gene_master_table:
    input:
        gtf = rules.rename_braker_gtf.output.gtf,
        tpm = rules.get_tpm.output.tsv,
        tes = lambda wc: config.get("EARLGREY_GTF_FOR_QUANT").get(wc.species),
        srna_se = rules.get_se_from_featurecounts_shortstack_potential_pseudogenes.output.rds,
        orthofinder = rules.orthofinder.output.odir,
    output:
        tsv = "results/DtriDaurAnnotate/master_table/{species}.all_genes.master_table.tsv.gz",
    conda:
        "../envs/edger.yaml",
    resources:
        mem_mb=10000,
        cpus_per_task=1,
        runtime=10,
    script:
        "../scripts/finalize/all_gene_master_table.R"

# rule get_functional_terms_per_gene:
#     input:
#         table = rules.all_gene_master_table.output.tsv,
#         interproscan = rules.interproscan.output.out,
#     output:
#         tsv = "results/DtriDaurAnnotate/functional_annotation/{species}.functional_terms_per_gene.tsv.gz",
#     resources:
#         mem_mb=10000,
#         cpus_per_task=1,
#         runtime=10,
#     conda:
#         "../envs/go_stuff.yaml",
#     script:
#         "../scripts/finalize/get_exhaustive_functional_terms_per_gene.R"


rule finalize:
    input:
        expand(rules.all_gene_master_table.output,species=SP)