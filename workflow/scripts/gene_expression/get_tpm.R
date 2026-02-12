library(tidyverse)
library(plyranges)
library(SummarizedExperiment)  
library(DESeq2)

se <-read_rds(ifelse(exists("snakemake"),snakemake@input$se,
                     "results/gene_expression/summarized-experiment-star/daur.se.rds"))


dds <- DESeqDataSet(se,design = ~1)

# https://haroldpimentel.wordpress.com/2014/05/08/what-the-fpkm-a-review-rna-seq-expression-units/
# alt approach:
# # calc rough tpm estimate per Mike Love suggestions:
# https://support.bioconductor.org/p/91218/#91256
# https://www.biostars.org/p/335187/
fpkm_mat <- fpkm(dds)

# for each column, dvide each value by the sum of the column
dat <- apply(fpkm_mat,2, function(x) {x/sum(x) * 1e6}) |>
  as_tibble(rownames='gene_id')

dat <- dat |>
  pivot_longer(-gene_id,names_to = "library",values_to = "tpm")

cutoff <- dat |> filter(str_detect(gene_id,"intron")) |> 
  arrange(-tpm) |> 
  group_by(gene_id) |> summarise(tpm=mean(tpm)) |> pull(tpm) |> mean()

dat <- dat |>
  mutate(cutoff = cutoff) |>
  mutate(expressed = tpm > cutoff)

write_tsv(dat,snakemake@output$tsv)
