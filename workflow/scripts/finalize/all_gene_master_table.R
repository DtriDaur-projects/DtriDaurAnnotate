library(plyranges)
library(tidyverse)
library(SummarizedExperiment)
library(edgeR)

gtf <- read_gff(ifelse(exists("snakemake"),snakemake@input$gtf,"results/braker3/daur.braker.gtf"))

gene_tpm <- read_tsv(ifelse(exists("snakemake"),snakemake@input$tpm,"results/gene_expression/star-tpm/daur.tpm.tsv.gz"))

srna_se <- read_rds(ifelse(exists("snakemake"),snakemake@input$srna_se,"results/smrna/featurecounts_shortstack/daur.se.rds"))

ortho_dir <- ifelse(exists("snakemake"),snakemake@input$orthofinder,"results/orthofinder/orthofinder/")
ortho <- sprintf("%s/Orthogroups/Orthogroups.tsv",ortho_dir)
ortho <- read_tsv(ortho)

# reshape orthofinder for binding to gene table
ortho <- ortho |>
  dplyr::select(Orthogroup,dtri,daur) |>
  pivot_longer(-Orthogroup) |>
  drop_na() |>
  mutate(value=map(value,str_split,", ")) |>
  unnest_auto(value) |> unnest_auto(value) |>
  dplyr::rename(species="name",gene_id="value")


# reshape tpm for binding to gene table
gene_tpm <- gene_tpm |>
  mutate(tissue = str_extract(library,"ovary|testis|embryo")) |>
  group_by(gene_id,tissue) |>
  summarize(mean_tpm = mean(tpm),expressed=all(expressed), .groups = "drop") |>
  pivot_wider(names_from = "tissue",values_from = c("mean_tpm","expressed"))


# reshape srna cts for binding to gene table
extract_srna_cts <- function(strand) {
  assay(srna_se,strand) |>
    edgeR::cpm() |>
    as_tibble(rownames="gene_id") |>
    dplyr::rename_with(~{sprintf("sRNA_cts_%s_%s",strand,str_extract(.x,"testis|testes|ovary|ovaries"))},.cols = -c(gene_id))
}

srna_cts <- assayNames(srna_se) |>
  set_names() |>
  map(extract_srna_cts) |>
  reduce(full_join,by="gene_id")

res <- gtf |>
  as_tibble() |>
  filter(type == "gene") |>
  left_join(gene_tpm,by="gene_id") |>
  left_join(srna_cts,by="gene_id") |> dplyr::select(-c(score,phase)) |>
  left_join(ortho, by="gene_id") |> dplyr::select(-species) |> mutate(Orthogroup=if_else(is.na(Orthogroup),gene_id,Orthogroup))

write_tsv(res,snakemake@output$tsv)


