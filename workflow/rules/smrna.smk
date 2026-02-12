
# ported from another workflow, so I'll use peppy here to make this easy
import peppy

pep_sm = peppy.Project("config/pep_sm.yaml")

def get_runs(sample,experiment):
    """
    Returns the run accessions for a given sample (biosample).
    """
    df = pep_sm.subsample_table[pep_sm.subsample_table.sample_name == sample]
    return list(set(df[df.Experiment == experiment].Run))

SMRNA_SAMPLES = [x.sample_name for x in pep_sm.samples if x.m_parent==x.f_parent]
DAUR_SMRNA_SAMPLES = [x.sample_name for x in pep_sm.samples if x.m_parent==x.f_parent and x.m_parent == "daur"]
DTRI_SMRNA_SAMPLES = [x.sample_name for x in pep_sm.samples if x.m_parent==x.f_parent and x.m_parent == "dtri"]

localrules: copy_reads
rule copy_reads:
    """
    We copied the reads to the results directory so that trimgalore results are named conveniently.
    """
    input:
        r1=lambda wc: pep_sm.get_sample(wc.sm_sample).path_r1,
    output:
        r1=temp("results/smrna/copied/{sm_sample}_r1.fastq.gz"),
    shell:
        """
        cp {input.r1} {output.r1}
        """

rule trim_galore_se:
    """
    We trimmed reads from the combined fastqs for each library with trim_galore.
    """
    input:
        r1=rules.copy_reads.output.r1,
    output:
        r1 = "results/smrna/trim_galore-se/{sm_sample}_r1_trimmed.fq.gz",
        report = "results/smrna/trim_galore-se/{sm_sample}_r1.fastq.gz_trimming_report.txt"
    params:
        seq = lambda wc: pep_sm.get_sample(wc.sm_sample).i7primer_seq,
        min_length = config.get("smRNA_MIN_LENGTH"),
        dir = "results/smrna/trim_galore-se/"
    resources:
        runtime=30,
        mem_mb=20000,
        cpus_per_task=24
    singularity:
        config.get("TRIMGALORE_CONTAINER")
    shell:
        """
        trim_galore --adapter {params.seq} \
            --length {params.min_length} \
            -o {params.dir} \
            -j {resources.cpus_per_task} \
            {input.r1}
        """

rule shortstack_ebwt:
    input:
        ref = lambda wc: expand(rules.create_ref_plus_mito_fa.output.fa,species=wc.rspecies),
        fai = lambda wc: expand(rules.create_ref_plus_mito_fa.output.fa,species=wc.rspecies),
    output:
        directory('results/smrna/shortstack/ebwt/{rspecies}')
    threads:
        12
    singularity:
        config.get("SHORTSTACK_CONTAINER")
    resources:
        mem_mb=config.get('SHORTSTACK_MEM'),
        cpus_per_task=12,
        runtime=20,
    shell:
        """
        mkdir -p {output} &&
        cp {input.ref} {output}/ref.fasta &&
        bowtie-build --threads {threads} {input.ref} {output}/ref &&
        samtools faidx {output}/ref.fasta
        """

rule shortstack:
    input:
        fq = rules.trim_galore_se.output.r1,
        idx = rules.shortstack_ebwt.output,
    output:
        directory('results/smrna/shortstack/run/{sm_sample}_vs_{rspecies}')
    params:
        dir = "results/smrna/shortstack/run/{sm_sample}_vs_{rspecies}/",
        mem = int(config.get('SHORTSTACK_MEM')/1000),
        dicermin = config.get("SHORTSTACK_DICERMIN"),
        dicermax = config.get("SHORTSTACK_DICERMAX")
    threads:
        64
    singularity:
        config.get("SHORTSTACK_CONTAINER")
    resources:
        mem_mb=config.get('SHORTSTACK_MEM'),
        cpus_per_task=64,
        runtime=1440,
    log:
        err="results/logs/smrna/shortstack/{sm_sample}_vs_{rspecies}.err",
        out="results/logs/smrna/shortstack/{sm_sample}_vs_{rspecies}.out"
    shell:
        """
        ShortStack --readfile {input.fq} --genomefile \
            {input.idx}/ref.fasta --outdir {output} --sort_mem {params.mem}G \
            --bowtie_cores {threads} --dicermin {params.dicermin} --dicermax {params.dicermax} 2> {log.err} > {log.out}
        """

rule samtools_index_shortstack:
    input:
        idir = rules.shortstack.output,
    output:
        'results/smrna/shortstack/{sm_sample}_vs_{rspecies}.indexed'
    singularity:
        config.get("SAMTOOLS_CONTAINER")
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=10,
    threads:
        1
    shell:
        """
        samtools index {input.idir}/*.bam
        touch {output}
        """


rule shortstack_to_bigwig:
    input:
        idir = rules.shortstack.output,
        bai = rules.samtools_index_shortstack.output,
    output:
        'results/smrna/shortstack/bigwig/{sm_sample}_vs_{rspecies}.bw'
    singularity:
        config.get("DEEPTOOLS_CONTAINER")
    resources:
        mem_mb=32000,
        cpus_per_task=24,
        runtime=30,
    threads:
        24
    shell:
        """
        bamCoverage -p {threads} -b {input.idir}/*.bam -o {output}
        """


# --------------------------------------------------------------------------------------------
# get smRNA counts for updated txome
# note that this only works for shortstack < 4.0! >4.0 uses condensed reads, so a single alignment will
# represent many reads.
# --------------------------------------------------------------------------------------------

rule featurecounts_shortstack_potential_pseudogenes:
    """
    CDS because that is all we get from miniprot, so keep this consistent with host genes
    -O assign reads to all overlapping features
    """
    input:
        gtf = rules.add_mito_cds_pep_to_filtered_braker.output.gtf,
        shortstack = lambda wc: expand("results/smrna/shortstack/run/{sm_sample}_vs_{rspecies}/",rspecies=wc.species,sm_sample=DAUR_SMRNA_SAMPLES if wc.species == "daur" else DTRI_SMRNA_SAMPLES),
    output:
        counts = temp("results/smrna/featurecounts_shortstack/{species}.counts-{sense}.tsv"),
        tsv = "results/smrna/featurecounts_shortstack/{species}.counts-{sense}.tsv.gz",
        summary = "results/smrna/featurecounts_shortstack/{species}.counts-{sense}.tsv.summary"
    singularity:
        config.get("SUBREAD_CONTAINER")
    params:
        direction = branch(evaluate("{sense} == 'antisense'"),"-s 2", branch(evaluate("{sense} == 'sense'"),"-s 1",branch(evaluate("{sense} == 'unstranded'"),"",""))),
        bams = lambda wc,input: [x + "/*bam" for x in input.shortstack]
    log:
        "results/logs/smrna/featurecounts_shortstack/{species}-{sense}.log"
    resources:
        mem_mb=32000,
        runtime=60,
        cpus_per_task=32
    threads:
        32
    shell:
        """
        featureCounts -t CDS -O -T {threads} {params.direction} -a {input.gtf} -o {output.counts} {params.bams} 2> {log}
        gzip -c {output.counts} > {output.tsv}
        """

rule get_se_from_featurecounts_shortstack_potential_pseudogenes:
    input:
        gtf = rules.add_mito_cds_pep_to_filtered_braker.output.gtf,
        sense = "results/smrna/featurecounts_shortstack/{species}.counts-sense.tsv.gz",
        antisense = "results/smrna/featurecounts_shortstack/{species}.counts-antisense.tsv.gz",
        unstranded = "results/smrna/featurecounts_shortstack/{species}.counts-unstranded.tsv.gz",
    output:
        rds = "results/smrna/featurecounts_shortstack/{species}.se.rds"
    conda:
        "../envs/de.yaml"
    params:
        feature_type = "CDS"
    resources:
        mem_mb=10000,
        runtime=10,
        cpus_per_task=1
    script:
        "../scripts/smrna/get_se_from_featurecounts_shortstack.R" 


# --------------------------------------------------------------------------------------------
# alternate approach to smRNA mapping, good for highly highly repetitive sequences
# --------------------------------------------------------------------------------------------

# rule bt1_index:
#     """
#     offrate is lowered from default 5 to make the index denser - this speeds up mapping with --all
#     https://gensoft.pasteur.fr/docs/bowtie/0.12.7/#bowtie-options-best
#     https://gensoft.pasteur.fr/docs/bowtie/0.12.7/#bowtie-build-options-o
#     """
#     input:
#         ref = lambda wc: expand(rules.finalize_assembly.output.fa,species=wc.rspecies),
#     output:
#         directory('results/smrna/bowtie-index/{rspecies}')
#     threads:
#         12
#     singularity:
#         config.get("BOWTIE1_CONTAINER")
#     resources:
#         mem_mb=24000,
#         cpus_per_task=12,
#         runtime=20,
#     shell:
#         """
#         mkdir -p {output} &&
#         cp {input.ref} {output}/ref.fasta &&
#         bowtie-build -o 2 --threads {threads} {input.ref} {output}/ref
#         """

# rule bt1_smrna:
#     input:
#         fq = rules.trim_galore_se.output.r1,
#         idx = rules.shortstack_ebwt.output,
#     output:
#         sam = temp('results/smrna/bowtie/{sm_sample}_vs_{rspecies}.sam')
#     singularity:
#         config.get("BOWTIE1_CONTAINER")
#     resources:
#         mem_mb=64000,
#         cpus_per_task=48,
#         runtime=12*60,
#     threads:
#         48
#     shell:
#         """
#         bowtie -p {threads} --sam -v 0 --all {input.idx}/ref {input.fq} > {output}
#         """

# ruleorder: samtools_sort_bt1_smrna > index_bam
# rule samtools_sort_bt1_smrna:
#     input:
#         sam = rules.bt1_smrna.output.sam,
#     output:
#         bam = 'results/smrna/bowtie/{sm_sample}_vs_{rspecies}.srt.bam',
#         bai = 'results/smrna/bowtie/{sm_sample}_vs_{rspecies}.srt.bam.bai'
#     singularity:
#         config.get("SAMTOOLS_CONTAINER")
#     resources:
#         mem_mb=24000,
#         cpus_per_task=24,
#         runtime=240,
#     threads:
#         24
#     shell:
#         """
#         samtools view -h -u -F 4 {input.sam} | samtools sort -@ {threads} -o {output.bam} -O BAM - 
#         samtools index -@ {threads} {output.bam}
#         """

# rule bt1_smrna_to_bigwig:
#     input:
#         bam = rules.samtools_sort_bt1_smrna.output.bam,
#         bai = rules.samtools_sort_bt1_smrna.output.bai,
#     output:
#         'results/smrna/bowtie-bw/{sm_sample}_vs_{rspecies}.bw'
#     singularity:
#         config.get("DEEPTOOLS_CONTAINER")
#     resources:
#         mem_mb=64000,
#         cpus_per_task=64,
#         runtime=60,
#     threads:
#         64
#     shell:
#         """
#         bamCoverage -p {threads} -b {input.bam} -o {output}
#         """

rule collect_smrna:
    input:
        expand("results/smrna/trim_galore-se/{sm_sample}_r1_trimmed.fq.gz",sm_sample=SMRNA_SAMPLES),
        expand(rules.shortstack_ebwt.output,rspecies=SP),
        expand("results/smrna/shortstack/run/{sm_sample}_vs_{rspecies}/",sm_sample=DAUR_SMRNA_SAMPLES,rspecies="daur"),
        expand("results/smrna/shortstack/run/{sm_sample}_vs_{rspecies}/",sm_sample=DTRI_SMRNA_SAMPLES,rspecies="dtri"),
        expand(rules.get_se_from_featurecounts_shortstack_potential_pseudogenes.output, species="dtri",sense=["antisense","sense","unstranded"]),
        expand(rules.get_se_from_featurecounts_shortstack_potential_pseudogenes.output, species="daur",sense=["antisense","sense","unstranded"]),
        #expand("results/smrna/shortstack/bigwig/{sm_sample}_vs_{rspecies}.bw",sm_sample=DAUR_SMRNA_SAMPLES,rspecies="daur"),
        #expand("results/smrna/shortstack/bigwig/{sm_sample}_vs_{rspecies}.bw",sm_sample=DTRI_SMRNA_SAMPLES,rspecies="dtri"),
        #expand(rules.bt1_smrna_to_bigwig.output,rspecies="dtri",sm_sample=DTRI_SMRNA_SAMPLES),
        #expand(rules.bt1_smrna_to_bigwig.output,rspecies="daur",sm_sample=DAUR_SMRNA_SAMPLES),