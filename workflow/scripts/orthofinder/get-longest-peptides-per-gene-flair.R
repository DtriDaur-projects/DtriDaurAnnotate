library(Biostrings)
library(plyranges)
library(tidyverse)

if (exists("snakemake")) {
  gtf <- snakemake@input$gtf
} else {
  gtf <- "results/HybridTestisONTDirect/transcriptomes/daur_testis-vs-daur.conservative.anno.gtf"
}

gtf <- read_gff2(gtf)

df <- gtf |> as_tibble() |>
  filter(coding == "TRUE") |>
  dplyr::select(gene_id,transcript_id,ORF_seq) |>
  mutate(ORF_len = map_int(ORF_seq,str_length)) |>
  group_by(gene_id) |>
  slice_max(ORF_len,with_ties = F) |>
  ungroup()

lkup <- df |>  
    dplyr::select(gene_id,transcript_id,ORF_len)

reppeps <- dplyr::select(df,transcript_id,ORF_seq) |>
  deframe() |>
  AAStringSet()


writeXStringSet(reppeps,snakemake@output$faa)
write_tsv(lkup,snakemake@output$tsv)
