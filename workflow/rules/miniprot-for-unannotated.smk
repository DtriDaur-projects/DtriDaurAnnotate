rule miniprot_for_unannotated:
    """
    https://github.com/lh3/miniprot/issues/50
         -M0 -k5
    -G 500k  - increased here bc y-linked genes can have very long introns
    F11 for increased frame shift and stop codon tolerance
    --outc 0.9 to make sure the majority of each protein is aligned
    --outs 0.9 to for more sensititivity to multicopy pseudogenes
    """
    input:
        aa = "results/orthofinder/representatives/dmel.faa",
        g = rules.create_ref_plus_mito_fa.output.fa,
    output:
        gff3 = "results/miniprot-for-unannotated/{species}.gff3",
    resources:
        mem_mb=64000,
        cpus_per_task=16,
        runtime=60,
    threads:
        16,
    shell:
        """
        miniprot -G 500k -N60 --outc 0.9 --outs 0.5 -M0 -k5 -F11 --aln --gff -t {threads} {input.g} {input.aa} > {output.gff3}
        """ 
rule collect_miniprot_for_unannotated:
    input:
        collect(rules.miniprot_for_unannotated.output,species=["dtri","daur"])

rule spaln_index_genome:
    input:
        g = rules.create_ref_plus_mito_fa.output.fa,
    output:
        multiext("results/spaln/indices/{species}/target_genome.","bkp","ent","grp","idx","seq"),
        g = "results/spaln/indices/{species}/target_genome.gf",
    threads: 
        4
    resources:
        mem_mb=24000,
        cpus_per_task=4,
        runtime=6,
    shell:
        """
        cp {input.g} {output.g}
        cd $(dirname {output.g})
        spaln -Wtarget_genome.bkp -KP -E -t {threads} -yX -XG 2000000 $(basename {output.g})
        """

rule spaln:
    input:
        g = rules.spaln_index_genome.output.g,
        pep = "results/orthofinder/representatives/dmel.faa",
    output:
        gff = "results/spaln/{species}.spaln-y.gff",
    threads: 32
    resources:
        mem_mb=96000,
        cpus_per_task=32,
        runtime=60*7,
    shell:
        """
        spaln -LS -Q7 -O0 -A1 -yX2 -S3 -M20 -XG 2000000 -g -t {threads} \
            -T InsectDm -yM1000000 -d $(dirname {input.g})/$(basename {input.g} .gf) {input.pep} > {output.gff}
        """

rule cluster_spaln:
    """
    agat makes sure a useful tag is propagated from each gene feature down to all children - makes like easier when selecting all
    children of the best scoring gene at a locus in rule select_best_spaln
    """
    input:
        gff = rules.spaln.output.gff,
    output:
        clustered_gff = "results/spaln/{species}.spaln.clustered.gff",
        gff = "results/spaln/{species}.spaln.clustered_and_propagated.gff",
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=12,
    shell:
        """
        gffread --cluster-only --keep-genes -F --keep-exon-attrs {input.gff} > {output.clustered_gff}
        agat_sq_add_locus_tag.pl --gff {output.clustered_gff} -p gene --li ID --lo ParentGene -o {output.gff}
        """

rule collect_spaln_for_unannotated:
    input:
        collect(rules.cluster_spaln.output,species=["dtri","daur"])

# rule select_best_spaln:
#     input:
#         gff = rules.cluster_spaln.output.gff,
#         dmel_gff = config.get("LIFTON_REF_GFF"),
#         muller_equivs = rules.rename_lifton_tx.output.tsv,
#     output:
#         gff = "results/spaln/{g}.spaln.best-per-locus.gff",
#     resources:
#         mem_mb=8000,
#         cpus_per_task=1,
#         runtime=12,
#     script:
#         "../scripts/select_best_spaln.R"