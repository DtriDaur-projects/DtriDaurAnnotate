library(tidyverse)
library(plyranges)
library(GenomicFeatures)

gtf <- ifelse(exists("snakemake"),snakemake@input$gtf,"results/expanded_gene_annotation/annotation/daur.miniprot_vs_masked.gffcompare.best_match_per_xloc.formatted.gtf") |>
  read_gff()

txdb <- makeTxDbFromGRanges(gtf)

tx_len <- transcriptLengths(txdb,with.cds_len = T) |>
  as_tibble() |>
  dplyr::select(gene_id,tx_name,cds_len)

# nhmmscan doesn't yield start<end for - strand hits, so do that on import here
# nhmmscan eval is in score col
bed <- ifelse(exists("snakemake"),snakemake@input$nhmmscan,"results/expanded_gene_annotation/nhmmscan/daur.combined.bed") |>
  read_tsv(col_names = c("seqnames","coord1","coord2","name","score","strand")) |>
  mutate(startend = map2(coord1,coord2,~{sort(c(.x,.y)) |> paste(collapse="-")})) |>
  separate(startend,into = c("start","end"),sep = "-",convert = T) |>
  dplyr::select(seqnames,start,end,name,score,strand) |>
  as_granges()



dat <- gtf |>
  filter(type == "transcript") |>
  as_tibble() |>
  dplyr::select(seqnames,gene_id,tx_name=transcript_id) |>
  left_join(tx_len,by = join_by(gene_id, tx_name))
  

te_bp <- bed |>
  reduce_ranges() |>
  as_tibble() |>
  group_by(tx_name=seqnames) |>
  summarise(te_bp=sum(width)) |>
  ungroup()

dat <- dat |>
  left_join(te_bp,by="tx_name") |>
  mutate(te_bp = replace_na(te_bp,0)) |>
  group_by(gene_id) |>
  slice_max(cds_len) |>
  ungroup() |>
  dplyr::select(-tx_name) |>
  distinct() |>
  dplyr::select(seqnames,gene_id,longest_cds_len = cds_len,longest_cds_te_bp = te_bp)

stopifnot((gtf$gene_id |> unique() |> length()) == (dat$gene_id |> unique() |> length()))


# add te_bp percentage
dat <- dat |> mutate(te_percent_of_longest_cds = longest_cds_te_bp/longest_cds_len)


write_tsv(dat,snakemake@output$tsv)