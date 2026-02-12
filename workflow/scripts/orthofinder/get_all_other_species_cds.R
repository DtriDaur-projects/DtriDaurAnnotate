library(tidyverse)
library(Biostrings)

if (exists("snakemake")) {
  fas <- snakemake@input$fas
  tsvs <- snakemake@input$tsvs
} else {
  fas <-  Sys.glob("results/orthofinder/other_species_raw/*.cds.raw.fa")
  tsvs <- Sys.glob("results/orthofinder/representatives/*.lkup.tsv")
}

names(tsvs) <- tsvs |> str_extract("(?<=\\/)[^/]+(?=\\.lkup)")

df <- map_df(tsvs,read_tsv,.id="species") |> filter(!species %in% c("daur","dtri"))

fas <- map(fas,readAAStringSet) |> Reduce(`c`,x=_)

names(fas) <- names(fas) |> str_extract("(?<=protein_id=).+?(?=\\])")

stopifnot(all(df$protein_id %in% names(fas)))

fas <- fas[df$protein_id]

stopifnot(anyDuplicated(names(fas)) == 0)

writeXStringSet(fas,snakemake@output$fa)