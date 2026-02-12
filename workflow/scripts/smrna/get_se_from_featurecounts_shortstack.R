library(tidyverse)
library(plyranges)
library(GenomicFeatures)
library(SummarizedExperiment)

if (exists("snakemake")) {
  sense <- snakemake@input$sense
  antisense <- snakemake@input$antisense
  unstranded <- snakemake@input$unstranded
} else {
  sense <- "results/y_linked_genes/featurecounts_shortstack/daur.counts-sense.tsv.gz"
  antisense <- "results/y_linked_genes/featurecounts_shortstack/daur.counts-antisense.tsv.gz"
  unstranded <- "results/y_linked_genes/featurecounts_shortstack/daur.counts-unstranded.tsv.gz"
}

read_featurecounts <- function(fl) {
  cts_df <- read_tsv(fl,skip = 1) |> 
    dplyr::rename_with(.fn= \(x) str_extract(x,"(?<=vs_(dtri|daur)\\/).+?(?=_r1_trimmed\\.bam)"),.cols = contains("bam"))
  
  
  cts <- dplyr::select(cts_df,-c(Chr,Start,End,Strand,Length)) |>
    column_to_rownames("Geneid") |>
    as.matrix()
  return(cts)
}


mats <- list(sense=sense,antisense=antisense,unstranded=unstranded) |>
  map(read_featurecounts)

stopifnot(all((rownames(mats$sense) == rownames(mats$antisense)) & (rownames(mats$sense) == rownames(mats$unstranded))))

# ------------------------------------------------------------------------------
# get assoc ranges
# -------------------------------------------------------------------------------

gtf <- makeTxDbFromGFF(ifelse(exists("snakemake"),snakemake@input$gtf,"results/y_linked_genes/distant_miniprot/daur.miniprot_vs_masked.gffcompare.best_match_per_xloc.annotated.gtf"))

# miniprot only has CDS
grl <- cdsBy(gtf,"gene")

grl <- grl[rownames(mats$unstranded)]

grl <- grl |> map(reduce_ranges) |> GRangesList()

se <- SummarizedExperiment(assays = mats,rowRanges = grl)

write_rds(se,snakemake@output$rds)