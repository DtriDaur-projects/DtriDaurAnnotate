library(Biostrings)
library(plyranges)
library(tidyverse)

if (exists("snakemake")) {
  gtf <- snakemake@input$gtf
  fa <- snakemake@input$fa
} else {
  gtf <- "results/orthofinder/other_species/raw/Dserrata.genomic.raw.gtf"
  fa <- "results/orthofinder/other_species/raw/Dserrata.pep.raw.faa"
}

peps <- readAAStringSet(fa)

names(peps) <- names(peps) |>
  str_extract(".+?(?=[[:space:]])")

tx <- read_gff(gtf)

representatives <- tx |>
  filter(type == "CDS") |>
  as_tibble() |>
  dplyr::select(gene_id,transcript_id,protein_id,start,end,width) |>
  group_by(gene_id,protein_id,transcript_id) |>
  summarise(coding_bp = sum(width)) |>
  group_by(gene_id) |>
  slice_max(coding_bp,with_ties = F) |>
  ungroup()

stopifnot(all(representatives$protein_id %in% names(peps)))

reppeps <- peps[representatives$protein_id]

writeXStringSet(reppeps,snakemake@output$faa)
write_tsv(representatives,snakemake@output$tsv)
