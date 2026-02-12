library(tidyverse)
library(plyranges)
library(rtracklayer)
library(Biostrings)

# script makes ID equivalence table for tRNA genes
# and synchronizes sequence names to match panspec format

daur <- ifelse(exists("snakemake"),snakemake@input$daur, "results/annotation/trnascan/daur.trna.bed")
dtri <- ifelse(exists("snakemake"),snakemake@input$dtri, "results/annotation/trnascan/dtri.trna.bed")

daur <- read_bed(daur)
dtri <- read_bed(dtri)

daur_fa <- ifelse(exists("snakemake"),snakemake@input$daur_fa, "results/annotation/trnascan/daur.trna.fasta")
dtri_fa <- ifelse(exists("snakemake"),snakemake@input$dtri_fa, "results/annotation/trnascan/dtri.trna.fasta")

daur_fa <- readDNAStringSet(daur_fa)
dtri_fa <- readDNAStringSet(dtri_fa)

# ---------------------
# make lookup table
# ---------------------

tRNA_to_lkup <- \(x,sp) x |>
    #mutate(loc = paste(sp,as.character(x),sep="#1#")) |>
    mutate(loc = as.character(x)) |>
    as_tibble() |>
    mutate(species=sp) |>
    mutate(Orthogroup = paste0("tRNA_",name)) |>
    mutate(gene_id = paste(sp,"tRNA",name,sep="_")) |>
    mutate(type = "tRNA") |>
    mutate(transcript_id = paste(gene_id,loc,sep="::")) |>
    dplyr::select(Orthogroup, species, gene_id, type,transcript_id, locus=loc)

daur_lkup <- tRNA_to_lkup(daur,"daur")

dtri_lkup <- tRNA_to_lkup(dtri,"dtri")

lkup <- bind_rows(daur_lkup,dtri_lkup)


# ---------------------
# rename sequences
# ---------------------

# note that i must add 1 because the sequence names are 0-indexed, but granges works with 1-indexed,
# so for the sake of consistency, i must add 1 to the sequence names
make_new_seqnames <- function(x,sp) {
    x |>
    str_remove("\\)") |>
    str_replace("\\(",":") |>
    str_replace("(?<=:)\\d+(?=-\\d)",as.character(1+as.integer(str_extract(x,"(?<=:)\\d+(?=-\\d)"))))
    }
    

names(daur_fa) <- make_new_seqnames(names(daur_fa),"daur")
names(dtri_fa) <- make_new_seqnames(names(dtri_fa),"dtri")

locus2tx <- dplyr::select(lkup,locus,transcript_id) |>
deframe()

names(daur_fa) <- locus2tx[names(daur_fa)] |> unname()
names(dtri_fa) <- locus2tx[names(dtri_fa)] |> unname()


# ---------------------
# rename features and seqnames in annotation
# ---------------------

#seqlevels(daur) <- paste0("daur#1#",seqlevels(daur))
#seqlevels(dtri) <- paste0("dtri#1#",seqlevels(dtri))

daur$gene_id <- paste0("daur_tRNA_",daur$name)
dtri$gene_id <- paste0("dtri_tRNA_",dtri$name)

daur$transcript_id <- paste0(daur$gene_id,"::",as.character(daur))
dtri$transcript_id <- paste0(dtri$gene_id,"::",as.character(dtri))

# ---------------------
# reformat to be gencode-like so we can easily quantify with it
# ---------------------
# format tRNA gtf
reformat_trna_gtf <- function(x) {
    genes <- plyranges::select(x,transcript_id, gene_id) |> mutate(type = "gene")
    exons <-  plyranges::select(x,transcript_id, gene_id) |> mutate(type = "exon")
    tx <- plyranges::select(x,transcript_id, gene_id) |> mutate(type = "transcript")

    bind_ranges(genes, tx, exons) |> sort() |> mutate(gene_type = "tRNA", source="trnascan")
}

daur <- reformat_trna_gtf(daur)
dtri <- reformat_trna_gtf(dtri)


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