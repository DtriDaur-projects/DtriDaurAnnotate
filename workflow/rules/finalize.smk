# --------------------------------------------------------------------------------------------
# table of all genes
# --------------------------------------------------------------------------------------------

rule all_gene_main_table:
    input:
        gtf = rules.filter_braker_results.output.gtf,
        tpm = rules.get_tpm.output.tsv,
        tes = lambda wc: config.get("EARLGREY_GTF_FOR_QUANT").get(wc.species),
        dmel = rules.find_equivs_orthofinder.output.tsv,
        mmseqs = rules.find_best_dmel_equivs_easysearch.output.tsv, 
        #srna_se = rules.get_se_from_featurecounts_shortstack_potential_pseudogenes.output.rds,
        orthofinder = rules.orthofinder.output.odir,
    output:
        tsv = "results/main_table/{species}.all_genes.main_table.tsv.gz",
    resources:
        mem_mb=10000,
        cpus_per_task=1,
        runtime=10,
    script:
        "../scripts/finalize/all_gene_main_table.R"

rule get_functional_terms_per_gene:
    input:
        table = rules.all_gene_main_table.output.tsv,
        interproscan = rules.interproscan.output.out,
    output:
        tsv = "results/functional_annotation/{species}.functional_terms_per_gene.tsv.gz",
    resources:
        mem_mb=10000,
        cpus_per_task=1,
        runtime=10,
    script:
        "../scripts/finalize/get_exhaustive_functional_terms_per_gene.R"

rule gene_gain_and_loss:
    input:
        dmel_equivs = rules.find_equivs_orthofinder.output.tsv,
        ogs = rules.find_equivs_orthofinder.output.orthogroups,
    output:
        three_spp_matrix = "results/orthofinder/three_spp_orthogroup_matrix.tsv.gz",
        vs_dmel = "results/orthofinder/copy_number_vs_dmel.tsv.gz",
        daur_vs_dtri = "results/orthofinder/daur_vs_dtri_copy_number.tsv.gz",
    resources:
        mem_mb=10000,
        cpus_per_task=1,
        runtime=10,
    script:
        "../scripts/orthofinder/gain_and_loss_of_genes.R"


rule finalize:
    input:
        expand(rules.all_gene_main_table.output,species=SP),
        expand(rules.get_functional_terms_per_gene.output,species=SP),
        rules.gene_gain_and_loss.output,