library(tidyverse)
library(Biostrings)
fl <- ifelse(exists('snakemake'),snakemake@input$tsv,"results/annotation/dmel_equivs/dmel_equivs_easysearch.unfilt.tsv")

lkup <- read_tsv("https://s3ftp.flybase.org/releases/FB2026_02/precomputed_files/genes/fbgn_fbtr_fbpp_expanded_fb_2026_02.tsv.gz",skip=4)

lkup <- lkup |> dplyr::select(gene_symbol,gene_ID,polypeptide_ID) |>
  drop_na() |>
  distinct()

df <- read_tsv(fl)

df <- df |> left_join(lkup,by=c(target="polypeptide_ID"))
  
# use bitscore (https://pmc.ncbi.nlm.nih.gov/articles/PMC3820096/)
# then tie break with outers
best <- df |>
  group_by(query) |>
  slice_max(bits) |>
  slice_min(evalue) |>
  slice_max(alnlen) |>
  slice_max(fident) |>
  slice_min(mismatch) |>
  ungroup()

# get rid of multiple isoforms with identical mapping (ie utr differences?)
best <- best |>
  dplyr::select(query,gene_symbol, gene_ID, fident,alnlen,tlen,tcov,evalue) |>
  distinct()
  
# handle special case of multicopy genes, such as histone genes, or any situation in which something 
# from our peptide set maps equally well to multiple dmel peps
best2 <- best |>
  nest(data=-query) |>
  mutate(representative = map(data,head,n=1),
         other_fbgn = map_chr(data,~if_else(nrow(.x)==1,NA,paste(.x$gene_ID,collapse=";")))) |>
  dplyr::select(-data) |>
  unnest(representative)

# check one best hit per input gene
stopifnot(length(unique(best2$query)) == nrow(best2))


# export this table
write_tsv(best2,snakemake@output$tsv)

# lastly, rewrite with peps renamed to include the dmel equiv or to use the gene symbol.
# intend this to be used for reciprocal pangene?
daur <- readAAStringSet(ifelse(exists('snakemake'),snakemake@input$daur,"results/annotation/orthofinder/proteomes/daur.fa"))
dtri <- readAAStringSet(ifelse(exists('snakemake'),snakemake@input$dtri,"results/annotation/orthofinder/proteomes/dtri.fa"))


lkp <- dplyr::select(best2,query,gene_symbol) |> distinct() |> deframe()


names(daur) <- map_chr(names(daur),
                       ~{ifelse(!.x %in% names(lkp),.x,paste(.x,lkp[.x],sep=":"))}
)


names(dtri) <- map_chr(names(dtri),
                       ~{ifelse(!.x %in% names(lkp),.x,paste(.x,lkp[.x],sep=":"))}
                       )

writeXStringSet(daur,snakemake@output$daur_dmel_equivs)
writeXStringSet(dtri,snakemake@output$dtri_dmel_equivs)