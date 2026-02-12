library(tidyverse)

dat <- read_tsv(ifelse(exists("snakemake"),snakemake@input$tsv,"results/gene_expression/star-tpm/daur.tpm.tsv.gz"))




dat <- dat |>
  mutate(cutoff = cutoff) |>
  mutate(expressed = tpm > cutoff)
