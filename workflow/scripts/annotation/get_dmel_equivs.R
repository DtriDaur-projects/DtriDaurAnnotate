library(tidyverse)
library(org.Dm.eg.db)
library(plyranges)
library(TxDb.Dmelanogaster.UCSC.dm6.ensGene)
library(AnnotationDbi)

# ------------------------------------------------------------------------------
# get dmel genes for each orthogroup
# ------------------------------------------------------------------------------

orthofinder <- ifelse(exists("snakemake"),
       snakemake@input$og,
       "~/amarel-matt/DtriDaurMain/y-chrom-drafter/results/annotation/orthofinder/output/")

orthofinder <- orthofinder |> paste0("/Results*/Phylogenetic_Hierarchical_Orthogroups/N0.tsv") |> Sys.glob()

message("Reading orthofinder file: ",orthofinder)

ogs <- read_tsv(orthofinder)

# more useful long format with no NAs
ogs2 <- ogs |>
  pivot_longer(-HOG:-`Gene Tree Parent Clade`,
               names_to = "species",values_to = "orthologs") |>
  drop_na()

dmel <- ogs2 |>
  dplyr::select(Orthogroup=HOG,gene_tree_parent_clade = `Gene Tree Parent Clade`,species,orthologs) |>
  filter(species == "dmelanogaster") |>
  mutate(orthologs = str_split(orthologs,", ")) |>
  unnest(orthologs) |>
  dplyr::select(Orthogroup,UNIPROT=orthologs)

# table of uniprot to dmel gene names
res <- AnnotationDbi::select(org.Dm.eg.db, 
              dmel$UNIPROT,  c("SYMBOL", "GENENAME","FLYBASE"),"UNIPROT")

res <- genes(TxDb.Dmelanogaster.UCSC.dm6.ensGene) |>
  as_tibble() |>
  dplyr::select(dmel_chr=seqnames,dmel_start=start,FLYBASE=gene_id) |>
  left_join(res,y=_)

dmel <- res |>
  dplyr::select(UNIPROT, DMEL_SYMBOL=SYMBOL,DMEL_FBGN=FLYBASE,dmel_chr,dmel_start) |>
  left_join(dmel,y=_)

write_tsv(dmel,snakemake@output$tsv)
write_tsv(ogs2,snakemake@output$orthogroups)