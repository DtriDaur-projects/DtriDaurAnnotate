rule star_index:
    input:
        fa = rules.create_ref_plus_mito_fa.output.fa,
        fai = rules.create_ref_plus_mito_fa.output.fai,
        gtf = rules.add_mito_cds_pep_to_filtered_braker.output.gtf,
    output:
        directory("results/gene_expression/star-indices/{species}/"),
    resources:
        runtime=60,
        mem_mb=64000,
        cpus_per_task=24,
    singularity:
        config.get("STAR_CONTAINER")
    threads:
        24
    shell:
        """
        mkdir -p {output} &&
        STAR --runMode genomeGenerate --genomeFastaFiles {input.fa} \
            --genomeDir {output} --sjdbGTFfile {input.gtf} \
            --runThreadN {threads} \
            --sjdbGTFfeatureExon CDS \
            --genomeSAindexNbases 12 \
            --outTmpDir _STAR_INDEX_{wildcards.species}
        """

rule star_align_genome:
    input:
        idx=rules.star_index.output,
        r1=rules.fastp_trim_rnaseq.output.r1,
        r2=rules.fastp_trim_rnaseq.output.r2,
    output:
        bam="results/gene_expression/star/{species}-{sample}/Aligned.sortedByCoord.out.bam",
        logfinal="results/gene_expression/star/{species}-{sample}/Log.final.out",
        counts = "results/gene_expression/star/{species}-{sample}/ReadsPerGene.out.tab",
        sj = "results/gene_expression/star/{species}-{sample}/SJ.out.tab",
        stargenome = directory("results/gene_expression/star/{species}-{sample}/_STARgenome"),
        pass1 = directory("results/gene_expression/star/{species}-{sample}/_STARpass1"),
        unmappedr1 = temp("results/gene_expression/star/{species}-{sample}/Unmapped.out.mate1"),
        unmappedr2 = temp("results/gene_expression/star/{species}-{sample}/Unmapped.out.mate2"),
        unmappedr1gz = "results/gene_expression/star/{species}-{sample}/Unmapped.out.mate1.gz",
        unmappedr2gz = "results/gene_expression/star/{species}-{sample}/Unmapped.out.mate2.gz",
    threads:
        12
    singularity:
        config.get("STAR_CONTAINER")
    resources:
        runtime=480,
        mem_mb=64000,
        cpus_per_task=8
    log:
        "results/logs/gene_expression/star/{species}-{sample}.log"
    params:
        odir  = "results/gene_expression/star/{species}-{sample}/"
    shell:
        """
        mkdir -p {params.odir} &&
        STAR \
        --genomeDir {input.idx} --runThreadN {threads} \
        --outFileNamePrefix {params.odir}/ \
        --genomeLoad NoSharedMemory --readFilesCommand gunzip -c \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMmapqUnique 60 \
        --readFilesIn {input.r1} {input.r2} \
        --outSAMmultNmax 1 \
        --outReadsUnmapped Fastx \
        --outSAMattributes All \
        --twopassMode Basic \
        --quantMode GeneCounts 2> {log}

        gzip -c {output.unmappedr1} > {output.unmappedr1gz}
        gzip -c {output.unmappedr2} > {output.unmappedr2gz}
        """

rule make_txdb:
    input:
        genes = rules.add_mito_cds_pep_to_filtered_braker.output.gtf,
        trna = "results/trnascan/{species}.trna.renamed.gtf",
        rrna = "results/barrnap/{species}.rrna.renamed.gtf",
        tes = lambda wc: config.get("EARLGREY_GTF_FOR_QUANT").get(wc.species),
    output:
        txdb = "results/gene_expression/{species}.txdb.sqlite"
    resources:
        runtime=60,
        mem_mb=16000,
        cpus_per_task=1
    shell:
        """
        pixi run -e txdb Rscript workflow/scripts/gene_expression/make_txdb.R {input.genes} {input.rrna} {input.trna} {input.tes} {output.txdb}
        """


rule get_se_from_star_via_rsubread:
    input:
        txdb = rules.make_txdb.output.txdb,
        #genes = rules.add_mito_cds_pep_to_filtered_braker.output.gtf,
        #trna = "results/trnascan/{species}.trna.renamed.gtf",
        #rrna = "results/barrnap/{species}.rrna.renamed.gtf",
        #tes = lambda wc: config.get("EARLGREY_GTF_FOR_QUANT").get(wc.species),
        bams = lambda wc: expand(rules.star_align_genome.output.bam,species=wc.species, sample = config.get("TOTAL_RNASEQ").get(wc.species)),
    output:
        rds = "results/gene_expression/summarized-experiment-star/{species}.se.rds",
        fc = "results/gene_expression/summarized-experiment-star/{species}.featurecounts.rds"
    params:
        rsubread_strand = 2,
    resources:
        mem_mb=48000,
        runtime=120,
        cpus_per_task=48
    script:
        "../scripts/gene_expression/get_se_from_star_via_rsubread_v2.R" 

rule get_tpm:
    input:
        se = rules.get_se_from_star_via_rsubread.output.rds,
    output:
        tsv = "results/gene_expression/star-tpm/{species}.tpm.tsv.gz"
    conda:
        "../envs/de.yaml"
    resources:
        mem_mb=10000,
        runtime=10,
        cpus_per_task=1
    script:
        "../scripts/gene_expression/get_tpm.R"

rule collect_gene_expression_results:
    input:
        expand(rules.star_align_genome.output.bam,species="daur", sample=config.get("TOTAL_RNASEQ").get("daur")),
        expand(rules.star_align_genome.output.bam,species="dtri", sample=config.get("TOTAL_RNASEQ").get("dtri")), 
        expand(rules.get_se_from_star_via_rsubread.output.rds,species=SP),
        expand(rules.get_tpm.output.tsv,species=SP),