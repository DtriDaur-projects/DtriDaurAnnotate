library(plyranges)
library(Biostrings)
library(tidyverse)
library(rtracklayer)

gtf <- read_gff(ifelse(exists("snakemake"), snakemake@input$gtf, "results/annotation/braker-renamed/daur.braker.gtf"))

r <- gtf |>
  filter(type == "CDS") |>
  as_tibble() |>
  dplyr::select(gene_id,transcript_id) |>
  distinct() |>
  group_by(gene_id) |>
  summarise(transcript_id = paste(transcript_id,collapse=";"),.groups = "drop") |>
  #filter(str_detect(transcript_id,";"))
  unite(x,gene_id,transcript_id,sep=";")

write_tsv(r,snakemake@output$splice,col_names = F)