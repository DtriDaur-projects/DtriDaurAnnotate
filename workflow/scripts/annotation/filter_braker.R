library(plyranges)
library(tidyverse)
library(Biostrings)

# ------------------------------------------------------------------------------
# import data
# ------------------------------------------------------------------------------

# genes
txome <- ifelse(exists("snakemake"),
                snakemake@input$gtf,
                "results/braker3/dtri.braker.gtf") |>
  read_gff()

aa <- ifelse(exists("snakemake"),
             snakemake@input$aa,
             "results/braker3/dtri.braker.aa.fasta") |>
  readAAStringSet()

cds <- ifelse(exists("snakemake"),
             snakemake@input$cds,
             "results/braker3/dtri.braker.codingseq.fasta") |>
  readDNAStringSet()

# repeatmasker
te_gtf <- read_gff(ifelse(exists("snakemake"),snakemake@input$tes,"../DtriDaurTransposons2/results/earlgrey-renamed/dtri.repeats.gtf"))
te_gtf <- te_gtf |> filter(type=="gene")

# nhmmscan of genes
te_bp <- read_tsv(ifelse(exists("snakemake"),snakemake@input$te_bp,"results/braker3/nhmmscan/dtri.te_bp.tsv.gz"))

# ------------------------------------------------------------------------------
# get list of genes with cds overlapping te
# ------------------------------------------------------------------------------
te_ol <- txome |>
  filter(type == "CDS") |>
  group_by(gene_id) |>
  reduce_ranges() |>
  ungroup()

te_ol <- split(te_ol,te_ol$gene_id) |>
  subsetByOverlaps(reduce_ranges(te_gtf),minoverlap = 300,ignore.strand=F) |>
  as_tibble() |>
  dplyr::select(gene_id) |>
  distinct() |>
  mutate(te_ol = T)

# ------------------------------------------------------------------------------
# te similarity via nhmmscan
# ------------------------------------------------------------------------------
te_sim <- te_bp |>
  filter(te_percent_of_longest_cds > 0.5)


# ------------------------------------------------------------------------------
# filter and export
# ------------------------------------------------------------------------------
filtered_txome <- txome |>
  #filter(!gene_id %in% te_ol$gene_id) |> # this removes plausibly real multicopy Y chr genes, e.g. Prosbeta copies
  filter(!gene_id %in% te_sim$gene_id)


aa_filt <- aa[names(aa) %in% filtered_txome$transcript_id]
cds_filt <- cds[names(cds) %in% filtered_txome$transcript_id]

write_gff2(filtered_txome,snakemake@output$gtf)
writeXStringSet(aa_filt,snakemake@output$aa)
writeXStringSet(cds_filt,snakemake@output$cds)

