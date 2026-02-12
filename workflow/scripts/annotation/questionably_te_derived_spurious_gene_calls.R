library(tidyverse)
library(plyranges)

# ------------------------------------------------------------------------------
# get equiv genes for each orthogroup
# ------------------------------------------------------------------------------

# get my reformatted orthofinder results - want to check if
# te overlappers have orthologs
orthofinder <- ifelse(exists("snakemake"),
                      snakemake@input$og,
                      "results/annotation/orthofinder-reshaped/orthogroups.tsv.gz") |>
  read_tsv()


hog_mapping <- orthofinder |>
  filter(species %in% c("daur","dtri")) |>
  mutate(orthologs = str_split(orthologs, ", ")) |>
  unnest(orthologs) |>
  dplyr::select(gene_id=orthologs,species,HOG) |>
  distinct()

hogs_in_dtridaur <- hog_mapping |>
  count(HOG,species) |>
  pivot_wider(names_from = species,values_from = n) |>
  mutate(across(c(dtri,daur),\(x)replace_na(x,0)))

# get df withdmel and other orthologs
hogs_in_other <- orthofinder |>
  dplyr::select(-c(OG,`Gene Tree Parent Clade`)) |>
  filter(!species %in% c("daur","dtri")) |>
  pivot_wider(names_from = species,values_from = orthologs) |>
  mutate(across(c(-HOG),~!is.na(.x))) |>
  rowwise() |>
  mutate(n_other_spp = sum(c_across(-c(HOG,dmelanogaster)))) |>
  ungroup() |>
  dplyr::select(c(HOG,dmelanogaster,n_other_spp))

hogs <- left_join(hogs_in_dtridaur,hogs_in_other, by="HOG") |> 
  left_join(hog_mapping,y=_,by="HOG") |>
  mutate(across(c(n_other_spp,dmelanogaster),\(x)replace_na(x,0)))

# get tes to check overlaps
tes <- ifelse(exists("snakemake"),
              snakemake@input$tes,
              "results/transposons/earlgrey-renamed/daur.repeats.bed") |> read_bed()

# get genes to check - only the exons - don't care if tes in introns
txome <- ifelse(exists("snakemake"),
              snakemake@input$gtf,
              "results/annotation/braker-renamed/daur.braker.gtf") |> 
  read_gff2()
  
exons <- filter(txome, type == "exon")

# ------------------------------------------------------------------------------
# get two classes of confidence - 
# 1. anything with exons overlapping tes
# 2. anything with exons overlapping tes and *currently* anything with less than 2 orthologs identified
# ------------------------------------------------------------------------------
# note on strandedness. one option is to only allow same-strand overlaps here.
# this would be because we are only looking to remove genes that
# are likely truly TEs - not genes that have coopted some sequence from TEs
# however, in my experience inspecting de novo repeat libraries, often the reported TE
# seems to be antisense - ie its expected orfs are on the opposite strand. so we elect
# to ignore strand to be more conservative.
te.overlapping <- subsetByOverlaps(exons,tes,minoverlap = 9,ignore.strand=T) |> 
  as_tibble() |>
  dplyr::select(seqnames,gene_id) |>
  distinct()

te.overlapping <- te.overlapping |>
  left_join(hogs,by="gene_id") |>
  mutate(dmelanogaster=replace_na(dmelanogaster,F),n_other_spp=replace_na(n_other_spp,0))


most.questionable <- te.overlapping |> filter(is.na(HOG) | !dmelanogaster & n_other_spp <= 1)

txome.nomostquestionable <- txome |> filter(!gene_id %in% most.questionable$gene_id)


write_tsv(te.overlapping,snakemake@output$tsv)
write_tsv(dplyr::select(most.questionable,gene_id),snakemake@output$most_questionable,col_names = F)
write_gff2(txome.nomostquestionable,snakemake@output$gtf)