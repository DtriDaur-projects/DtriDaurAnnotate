library(tidyverse)
library(plyranges)

# ------------------------------------------------------------------------------
# gene lookups
# ------------------------------------------------------------------------------
daur_tx <- read_gff(ifelse(exists("snakemake"),snakemake@input$daur,"~/amarel-matt/DtriDaurMain/y-chrom-drafter/results/annotation/braker-renamed/daur.braker.gtf"))
dtri_tx <- read_gff(ifelse(exists("snakemake"),snakemake@input$dtri, "~/amarel-matt/DtriDaurMain/y-chrom-drafter/results/annotation/braker-renamed/dtri.braker.gtf"))

daur_genes <- daur_tx |> filter(type == "gene")
dtri_genes <- dtri_tx |> filter(type == "gene")

orthofinder <- ifelse(exists("snakemake"),
       snakemake@input$og,
       "~/amarel-matt/DtriDaurMain/y-chrom-drafter/results/annotation/orthofinder/output/")

orthofinder <- orthofinder |> paste0("/Results*/Phylogenetic_Hierarchical_Orthogroups/N0.tsv") |> Sys.glob() |> pluck(1)

message("Reading orthofinder file: ",orthofinder)

ogs <- read_tsv(orthofinder)

# ------------------------------------------------------------------------------
# get daur, dtri genes for each orthogroup
# ------------------------------------------------------------------------------

# primary orthogroups computed by orthofinder, includes all genes that actually have orthologs
lkup <- ogs |>
  dplyr::select(Orthogroup=HOG,daur,dtri) |>
  pivot_longer(c(daur,dtri),names_to = "species",values_to = "gene_id") |>
  mutate(gene_id=str_split(gene_id,", ")) |>
  unnest(gene_id) |>
  drop_na()

# annotate as sco or regular ortholog
lkup <- lkup |>
  group_by(Orthogroup) |>
  mutate(type = ifelse("daur" %in% species & "dtri" %in% species & length(unique(gene_id))==2,"SCO","ortholog")) |>
  ungroup()

# fun to id and get genes that are not included in orthogroups, present in only 1 species
genes_2_nonortho <- \(x,sp) x |>
  as_tibble() |> 
  dplyr::select(Orthogroup=gene_id) |> 
  mutate(species = sp, gene_id = Orthogroup) |> 
  filter(!gene_id %in% lkup$gene_id) |>
  mutate(type = "nonortho")

daur_nonortho <- daur_genes |> genes_2_nonortho("daur")
dtri_nonortho <- dtri_genes |> genes_2_nonortho("dtri")

# add back genes with no orthologs
lkup <- bind_rows(lkup,daur_nonortho,dtri_nonortho)

# sanity check: all genes accounted for
stopifnot(all(daur_genes$gene_id %in% lkup$gene_id))
stopifnot(all(dtri_genes$gene_id %in% lkup$gene_id))

# ------------------------------------------------------------------------------
# add all tx - so we can easily get a lookup table that works for salmon, rsem, or simply
# adding counts from multiple rows in a count matrix that correspond to same gene or orthogroup
# ------------------------------------------------------------------------------
tx_2_gene <- \(x,sp) x |> 
  filter(type == "transcript") |>
  as_tibble() |>
  dplyr::select(transcript_id,gene_id) |>
  distinct() 

daur_tx2gene <- tx_2_gene(daur_tx,"daur")
dtri_tx2gene <- tx_2_gene(dtri_tx,"dtri")

tx2gene <- bind_rows(daur_tx2gene,dtri_tx2gene)

lkup <- lkup |> left_join(tx2gene)

# sanity check: all genes accounted for
stopifnot(all(filter(daur_tx,type=="transcript")$transcript_id %in% lkup$transcript_id))
stopifnot(all(filter(dtri_tx,type=="transcript")$transcript_id %in% lkup$transcript_id))

write_tsv(lkup,snakemake@output$tsv)