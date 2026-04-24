"""
Thanks gemini for help with perl/awk/sed
"""

localrules: get_arthropoda_peptides
# https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/
rule get_arthropoda_peptides:
    output:
        temp("results/braker3/arthropoda_odb12.fa")
    params:
        url = config.get("ATHROPODA_ORTHODB")
    shell:
        """
        curl -o {output}.gz {params.url} &&
        gunzip {output}.gz
        """


rule braker3:
    input:
        bams = lambda wc: expand(rules.annotation_sort_rnaseq_hisat2.output.bam,species=wc.species,sample=config.get("TOTAL_RNASEQ").get(wc.species)),
        bais = lambda wc: expand(rules.annotation_sort_rnaseq_hisat2.output.bai,species=wc.species,sample=config.get("TOTAL_RNASEQ").get(wc.species)),
        g = lambda wc: config.get("SOFTMASKED_GENOMES").get(wc.species),
        prot = rules.get_arthropoda_peptides.output,
    output:
        odir =  directory("results/braker3/{species}"),
    resources:
        runtime=60*24*3,
        mem_mb=64000,
        cpus_per_task=48,
    threads: 48
    singularity:
        config.get("BRAKER3_CONTAINER")
    params:
        bams = lambda wc, input: ",".join([os.path.realpath(x) for x in input.bams])
    shell:
        """

        GENOME_PATH=$(realpath {input.g})
        PROTEIN_PATH=$(realpath {input.prot})
        
        mkdir -p {output.odir}
        cd {output.odir}
        
        cp -r /opt/Augustus/config .
        export AUGUSTUS_CONFIG_PATH=$(realpath config)

        rm -rf braker/

        braker.pl --threads {threads} --species {wildcards.species} \
            --busco_lineage diptera \
            --genome $GENOME_PATH --prot_seq $PROTEIN_PATH \
            --bam {params.bams}
        """

rule rename_braker_fa:
    """
    rename the protein and cds fasta files output by braker, also remove stop codons (causes problems downstream)
    """
    input:
        fa_dir = "results/braker3/{species}/",
    output:
        aa = "results/braker3/{species}.braker.aa.fasta",
        cds = "results/braker3/{species}.braker.codingseq.fasta",
    params:
        aa = lambda wc, input: input.fa_dir + "/braker/braker.aa",
        cds = lambda wc, input: input.fa_dir + "/braker/braker.codingseq",
    shell:
        """
        awk '{{ gsub(/\*/,""); print }}' {params.aa} | perl -p -e "s/^>/>{wildcards.species}_/g" > {output.aa}
        cat {params.cds} | perl -p -e "s/^>/>{wildcards.species}_/g" > {output.cds}
        """

rule rename_braker_gtf:
    """
    rename the gene ids in the gtf file, and reformat to be more gencode-like (known compatibility with other tools)
    """
    input:
        dir = "results/braker3/{species}/",
    output:
        gtf = "results/braker3/{species}.braker.gtf",
    params:
        gtf = lambda wc, input: input.dir + "/braker/braker.gtf",
    conda:
        "../envs/egdb.yaml"
    resources:
        runtime=10,
        mem_mb=8000,
        cpus_per_task=1,
    script:
        "../scripts/annotation/rename_braker_gtf.R"


# ---------------------------------------------------------------------------------------
# TE annotation
# ---------------------------------------------------------------------------------------


localrules: get_dfam_hmm_for_expanded_annotation
rule get_dfam_hmm_for_expanded_annotation:
    output:
        dfam = "results/dfam/dfam.hmm"
    shell:
        """
        wget -O {output.dfam}.gz https://www.dfam.org/releases/Dfam_3.8/families/Dfam_curatedonly.hmm.gz
        gunzip {output.dfam}.gz
        """

rule hmmpress_dfam_for_expanded_annotation:
    input:
        hmm = rules.get_dfam_hmm_for_expanded_annotation.output.dfam
    output:
        h3i = "results/dfam/dfam.hmm.h3i",
        h3f = "results/dfam/dfam.hmm.h3f",
        h3m = "results/dfam/dfam.hmm.h3m",
        h3p = "results/dfam/dfam.hmm.h3p",
    resources:
        mem_mb=10000,
        runtime=60,
        cpus_per_task=1
    threads: 1
    singularity:
        config.get("HMMER_CONTAINER")
    shell:
        """
        hmmpress -f {input.hmm}
        """

te_scan_parts = 100
rule seqkit_split_expanded_genes_for_nhmmscan:
    input:
        fa = rules.rename_braker_fa.output.cds,
    output:
        odir = expand("results/braker3/nhmmscan/{{species}}/{{species}}.braker.codingseq.part_{part}.fasta",part=[f"{num:03}" for num in range(1,te_scan_parts+1)])
    resources:
        mem_mb=10000,
        runtime=10,
        cpus_per_task=1
    threads: 1
    singularity:
        config.get("SEQKIT_CONTAINER")
    params:
        part = te_scan_parts
    shell:
        """
        seqkit split -p {params.part} --by-id-prefix '' -O $( dirname {output.odir[0]} )/ {input.fa}
        """


rule dfam_nhmmscan_expanded_genes:
    """
    format of tblout http://eddylab.org/software/hmmer/Userguide.pdf at page 69
    cut -f 3,7,8,1,13,12
    not that on pg 21 of the same document, it says nhmmscan generally faster without multithreading
    3 qname
    7 alifrom ; start of the alignment in the query, though the docs call this the target I think that's a typo, based on extracting sequence from these regions on the query and searching them against the DFAM database via dfam website
        regardless, an approximation of the number of nucleotides that are in the match, assuming no major deletions
    8 alito ; end of the alignment in the query
    1 tname ; name of the target sequence
    13 evalue
    12 strand
    """
    input:
        fa = "results/braker3/nhmmscan/{species}/{species}.braker.codingseq.part_{part}.fasta",
        hmm = rules.get_dfam_hmm_for_expanded_annotation.output.dfam,
        hmmpress = rules.hmmpress_dfam_for_expanded_annotation.output,
    output:
        tsv = "results/braker3/nhmmscan/{species}/{part}.tsv",
        bed = "results/braker3/nhmmscan/{species}/{part}.bed",
    resources:
        mem_mb=32000,
        runtime=120,
        cpus_per_task=3
    threads: 2
    singularity:
        config.get("HMMER_CONTAINER")
    log:
        "results/logs/nhmmscan/{species}.{part}.log"
    shell:
        """
        nhmmscan --cpu {threads} -E 0.01 --tblout {output.tsv} {input.hmm} {input.fa} > {log}
        tail -n +3 {output.tsv} | tr -s [:blank:] '\t' | awk '{{print $3,$7,$8,$1,$13,$12}}' > {output.bed}
        """


localrules: collect_dfam_nhmmscan_expanded_genes
rule collect_dfam_nhmmscan_expanded_genes:
    input:
        expand("results/braker3/nhmmscan/{{species}}/{part}.bed", part=[f"{num:03}" for num in range(1,te_scan_parts+1)])
    output:
        bed = "results/braker3/nhmmscan/{species}.combined.bed"
    shell:
        """
        cat {input} | grep -v '[[:space:]]#' | tr -s [:blank:] '\t' > {output.bed}
        """

rule get_te_bp_on_expanded_gene_sets:
    input:
        gtf = rules.rename_braker_gtf.output.gtf,
        nhmmscan = rules.collect_dfam_nhmmscan_expanded_genes.output.bed,
    output:
        tsv = "results/braker3/nhmmscan/{species}.te_bp.tsv.gz",
    resources:
        mem_mb=10000,
        cpus_per_task=1,
        runtime=10,
    conda:
        "../envs/egdb.yaml",
    script:
        "../scripts/annotation/get_te_bp_on_expanded_gene_set.R"

# -----------------------------------------------------------------------------

rule filter_braker_results:
    input:
        cds = rules.rename_braker_fa.output.cds,
        aa = rules.rename_braker_fa.output.aa,
        gtf = rules.rename_braker_gtf.output.gtf,
        tes = lambda wc: config.get("EARLGREY_GTF_FOR_QUANT").get(wc.species),
        te_bp = rules.get_te_bp_on_expanded_gene_sets.output.tsv,
    output:
        gtf = "results/braker3/{species}.braker.filt.gtf",
        aa = "results/braker3/{species}.braker.filt.aa.fasta",
        cds = "results/braker3/{species}.braker.filt.cds.fasta",
    resources:
        mem_mb=10000,
        cpus_per_task=1,
        runtime=10,
    conda:
        "../envs/egdb.yaml"
    script:
        "../scripts/annotation/filter_braker.R"

rule create_mito_gtf:
    input:
        gbf = lambda wc: config.get("MITO_GBF").get(wc.species)
    output:
        wd = directory("results/cleaned_refs/mito_bioconvert_workdirs/{species}"),
        gtf = "results/cleaned_refs/{species}.mito.gtf",
        gff = "results/cleaned_refs/{species}.mito.gff",
    conda:
        "../envs/bioconvert_bioperl.yaml"
    shell:
        """
        bp_genbank2gff3 -o {output.wd} -y {input.gbf}
        bioconvert gff32gtf {output.wd}/unknown.gff {output.gtf}
        cp {output.wd}/unknown.gff {output.gff}
        """

rule create_ref_plus_mito_fa:
    """
    assumes the mito fa from mitoz has an annoying ; which will not show up in the gtf from the gbf file
    credit gemini for help with awk
    """
    input:
        fa = lambda wc: config.get("SOFTMASKED_GENOMES").get(wc.species),
        mitofa = lambda wc: config.get("MITO_GENOME").get(wc.species),
    output:
        fa = "results/cleaned_refs/{species}-plus-mito.fasta",
        fai = "results/cleaned_refs/{species}-plus-mito.fasta.fai",
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    shell:
        """
        cat {input.fa} > {output.fa}
        awk '/^>/ {{sub(/;.*/, "");}} {{print}}' {input.mitofa} >> {output.fa}
        samtools faidx {output.fa}
        """

rule add_mito_cds_pep_to_filtered_braker:
    """
    assumes the mito fa from mitoz has an annoying ; which will not show up in the gtf from the gbf file
    credit gemini for partial assistance debugging the awk code

    add "{wildcards.species}_" after print ">" if species required
    """
    input:
        mitoaa = lambda wc: config.get("MITO_PEPS").get(wc.species),
        mitocds = lambda wc: config.get("MITO_CDS").get(wc.species),
        mitogtf = rules.create_mito_gtf.output.gtf,
        aa = rules.filter_braker_results.output.aa,
        cds = rules.filter_braker_results.output.cds,
        gtf = rules.filter_braker_results.output.gtf,
    output:
        aa = "results/braker3/{species}.braker.filt.plus-mito.aa.fasta",
        cds = "results/braker3/{species}.braker.filt.plus-mito.cds.fasta",
        gtf = "results/braker3/{species}.braker.filt.plus-mito.gtf",
    shell:
        """
        cat {input.aa} <(awk -F';' '/>/ {{print ">" $2}} !/>/ {{print $0}}' {input.mitoaa}) > {output.aa}
        cat {input.cds} <(awk -F';' '/>/ {{print ">" $2}} !/>/ {{print $0}}' {input.mitocds}) > {output.cds}
        cat {input.gtf} {input.mitogtf} > {output.gtf}
        """



rule collect_renamed_braker_res:
    input:
        expand(rules.braker3.output,species=SP),
        aa = expand("results/braker3/{species}.braker.aa.fasta",species=SP),
        cds = expand("results/braker3/{species}.braker.codingseq.fasta",species=SP),
        gtf = expand("results/braker3/{species}.braker.gtf",species=SP),
        te_bp = expand(rules.get_te_bp_on_expanded_gene_sets.output,species=SP),
        filter_braker = expand(rules.filter_braker_results.output,species=SP),
        mito_plus_braker = expand(rules.add_mito_cds_pep_to_filtered_braker.output,species=SP),
        new_ref = expand(rules.create_ref_plus_mito_fa.output,species=SP)

