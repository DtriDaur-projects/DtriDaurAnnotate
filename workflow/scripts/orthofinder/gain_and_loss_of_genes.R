library(tidyverse)

# get all orthogroups found in dmel, with all gene names we can find

if (exists("snakemake")) {
  dmel_equivs_fl <- snakemake@input$dmel_equivs
  ogs_fl <- snakemake@input$ogs
} else {
  dmel_equivs_fl <- "results/orthofinder/dmel_equivs.orthofinder.tsv.gz"
  ogs_fl <- "results/orthofinder/orthogroups.tsv.gz"
}


dmel_equivs <- read_tsv(dmel_equivs_fl)

dmel_equivs <- dmel_equivs |>
  group_by(Orthogroup) |>
  summarise(dmel_symbols = paste(unique(sort(DMEL_SYMBOL)),collapse=";"))

ogs <- read_tsv(ogs_fl)

ogs <- ogs |>
  filter(species %in% c("daur","dtri","dmel")) |>
  mutate(orthologs = map(orthologs,~unlist(str_split(.x,", ")))) |>
  unnest(orthologs)

# 5 col - hog - dmel symbols - dtri - daur - dmel
dat0 <- ogs |>
  group_by(HOG) |>
  summarise(dtri=sum(species=="dtri"),
            daur=sum(species=="daur"),
            dmel=sum(species=="dmel"),
            .groups = "drop") |>
  left_join(dmel_equivs, by=c("HOG"="Orthogroup"))

dat0$HOG |> anyDuplicated() |> (\(x) x == 0 )() |> stopifnot()

# ------------------------------------------------------------------------------
# gain/loss relative to melanogaster
# ------------------------------------------------------------------------------
message("vs dmel...")
dat1 <- dat0  |>
  #dplyr::select(-dmel_symbols) |>
  filter(if_any(where(is.numeric), ~ . != 0)) |>
  pivot_longer(c(dtri,daur),names_to = "species",values_to = "n") |>
  mutate(expansion_factor = n/dmel) |>
  filter(dmel>0 | n>0) |> # don't consider dmel/(dtri|daur) pairs where both have 0 members of an orthogroup
  mutate(l2f = log2(expansion_factor)) |>
  mutate(direction = case_when(sign(l2f)==1~"+",
                               sign(l2f)==-1~"-",
                               l2f==0~"")) |>
  mutate(unsigned_expansion_factor=2^abs(l2f)) |>
  mutate(binned_expansion_factor = case_when(direction=="-"~round(unsigned_expansion_factor),
                                             direction=="+"~round(unsigned_expansion_factor),
                                             direction==""~1)) |>
  mutate(label = case_when(direction==""  | binned_expansion_factor == 1 ~"1x",
                           is.infinite(binned_expansion_factor) & direction=="-" ~"missing",
                           is.infinite(binned_expansion_factor) & direction=="+" ~"novel",
                           direction=="-"~sprintf("1/%sx",binned_expansion_factor),
                           direction=="+"~sprintf("%sx",binned_expansion_factor),
  )) |>
  #mutate(label = if_else(label=="-Infx","missing",label)) |>
  mutate(label=fct_reorder(label,l2f))


# ------------------------------------------------------------------------------
# between species
# ------------------------------------------------------------------------------
message("between species...")
dat2 <- dat0 |>
  #dplyr::select(-dmel_symbols) |>
  dplyr::select(-dmel) |>
  filter((dtri + daur) > 0) |>
  mutate(expansion_factor = daur/dtri) |>
  mutate(l2f = log2(expansion_factor)) |>
  mutate(direction = case_when(sign(l2f)==1~"+",
                               sign(l2f)==-1~"-",
                               l2f==0~"")) |>
  mutate(unsigned_expansion_factor=2^abs(l2f)) |>
  mutate(binned_expansion_factor = case_when(direction=="-"~round(unsigned_expansion_factor),
                                             direction=="+"~round(unsigned_expansion_factor),
                                             direction==""~1)) |>
  mutate(label = case_when(direction=="" | binned_expansion_factor == 1 ~"1x",
                           is.infinite(binned_expansion_factor) & direction=="-" ~"_triauraria_ only",
                           is.infinite(binned_expansion_factor) & direction=="+" ~"_auraria_ only",
                           direction=="-"~sprintf("1/%sx",binned_expansion_factor),
                           direction=="+"~sprintf("%sx",binned_expansion_factor))) |>
  #mutate(label = if_else(label=="-Infx","missing",label)) |>
  mutate(label=fct_reorder(label,l2f))

message("writing 3 spp matrix...")
write_tsv(dat0,snakemake@output$three_spp_matrix)

message("writing changes vs dmel...")
write_tsv(dat1,snakemake@output$vs_dmel)

message("writing daur vs. dtri changes...")
write_tsv(dat2,snakemake@output$daur_vs_dtri)
