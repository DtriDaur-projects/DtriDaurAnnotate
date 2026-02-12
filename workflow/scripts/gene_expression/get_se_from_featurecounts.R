library(tidyverse)
library(plyranges)
library(GenomicFeatures)
library(SummarizedExperiment)

if (exists("snakemake")) {
  fl <- snakemake@input$cts
} else {
  fl <- Sys.glob("results/gene_expression/featurecounts_hisat2/daur.counts-sense.tsv.gz")
}


cts_df <- read_tsv(fl,skip = 1) |> 
  dplyr::rename_with(.fn= \(x) str_extract(x,"(?<=align\\/).+?(?=\\.bam)"),.cols = contains("bam"))


cts <- dplyr::select(cts_df,-c(Chr,Start,End,Strand,Length)) |>
  column_to_rownames("Geneid") |>
  as.matrix()

# ------------------------------------------------------------------------------
# get assoc ranges
# -------------------------------------------------------------------------------

gtf <- makeTxDbFromGFF(ifelse(exists("snakemake"),snakemake@input$gtf,"results/annotation/braker-renamed/daur.braker.gtf"))

feature_type <- ifelse(exists("snakemake"),snakemake@params$feature_type,"exons")

if (feature_type == "exons") {
  grl <- exonsBy(gtf,"gene")
} else if (feature_type == "CDS") {
  grl <- cdsBy(gtf,"gene")
} else {
  stop()
}

grl <- grl[rownames(cts)]

grl <- grl |> map(reduce_ranges) |> GRangesList()

se <- SummarizedExperiment(assays = list(counts=cts),rowRanges = grl)

write_rds(se,snakemake@output$rds)