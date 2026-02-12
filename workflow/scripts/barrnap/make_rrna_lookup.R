library(tidyverse)
library(plyranges)
library(Biostrings)
library(rtracklayer)

# script makes ID equivalence table for rRNA genes
# and synchronizes sequence names to match panspec format

daur <- ifelse(exists("snakemake"),snakemake@input$daur, "results/annotation/barrnap/daur.rrna.gff")
dtri <- ifelse(exists("snakemake"),snakemake@input$dtri, "results/annotation/barrnap/dtri.rrna.gff")

daur_fa <- ifelse(exists("snakemake"),snakemake@input$daur_fa, "results/annotation/barrnap/daur.rrna.fa")
dtri_fa <- ifelse(exists("snakemake"),snakemake@input$dtri_fa, "results/annotation/barrnap/dtri.rrna.fa")

daur <- read_gff(daur)
dtri <- read_gff(dtri)

daur_fa <- readDNAStringSet(daur_fa)
dtri_fa <- readDNAStringSet(dtri_fa)

# ---------------------
# make lookup table
# ---------------------
rRNA_to_lkup <- \(x,sp) x |>
    #mutate(loc = paste(sp,as.character(x),sep="#1#")) |>
    mutate(loc = as.character(x)) |>
    as_tibble() |>
    mutate(species=sp) |>
    mutate(Orthogroup = Name) |>
    mutate(gene_id = paste(sp,Name,sep="_")) |>
    mutate(type = "rRNA") |>
    mutate(transcript_id = paste(gene_id,loc,sep="::")) |>
    dplyr::select(Orthogroup, species, gene_id, type,transcript_id)

daur_lkup <- rRNA_to_lkup(daur,"daur")

dtri_lkup <- rRNA_to_lkup(dtri,"dtri")

lkup <- bind_rows(daur_lkup,dtri_lkup)

# ---------------------
# rename sequences
# ---------------------

# note that i must add 1 because the sequence names are 0-indexed, but granges works with 1-indexed,
# so for the sake of consistency, i must add 1 to the sequence names
make_new_seqnames <- function(x,sp) {
    paste0(sp,"_",x) |>
    str_remove("\\)") |>
    str_replace("\\(",":") |>
    #str_replace("::",paste0("::",sp,"#1#")) |>
    str_replace("(?<=:)\\d+(?=-\\d)",as.character(1+as.integer(str_extract(x,"(?<=:)\\d+(?=-\\d)"))))
}
    

names(daur_fa) <- make_new_seqnames(names(daur_fa),"daur")
names(dtri_fa) <- make_new_seqnames(names(dtri_fa),"dtri")


# ---------------------
# rename features and seqnames in gff
# ---------------------

#seqlevels(daur) <- paste0("daur#1#",seqlevels(daur))
#seqlevels(dtri) <- paste0("dtri#1#",seqlevels(dtri))

daur$gene_id <- paste0("daur_",daur$Name)
dtri$gene_id <- paste0("dtri_",dtri$Name)

daur$transcript_id <- paste0(daur$gene_id,"::",as.character(daur))
dtri$transcript_id <- paste0(dtri$gene_id,"::",as.character(dtri))

# ---------------------
# format rRNA gtf to gencode-like format so we an easily quantify with it
# ---------------------
reformat_rrna_gtf <- function(x) {
    genes <- plyranges::select(x,transcript_id, gene_id, source) |> mutate(type = "gene")
    exons <-  plyranges::select(x,transcript_id, gene_id, source) |> mutate(type = "exon")
    tx <- plyranges::select(x,transcript_id, gene_id, source) |> mutate(type = "transcript")

    bind_ranges(genes, tx, exons) |> sort() |> mutate(gene_type = "rRNA")
}

daur <- reformat_rrna_gtf(daur)
dtri <- reformat_rrna_gtf(dtri)

# ---------------------
# sanity check
# ---------------------

stopifnot(all(daur$transcript_id %in% lkup$transcript_id))
stopifnot(all(dtri$transcript_id %in% lkup$transcript_id))

stopifnot(all(names(daur_fa) %in% lkup$transcript_id))
stopifnot(all(names(dtri_fa) %in% lkup$transcript_id))

# ---------------------
# export
# ---------------------

write_tsv(lkup,snakemake@output$tsv)
writeXStringSet(daur_fa,snakemake@output$daur_fa)
writeXStringSet(dtri_fa,snakemake@output$dtri_fa)
export(daur,snakemake@output$daur_gtf)
export(dtri,snakemake@output$dtri_gtf)
