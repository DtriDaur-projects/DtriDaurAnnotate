library(plyranges)
library(Biostrings)
library(tidyverse)
library(rtracklayer)

species <- ifelse(exists("snakemake"), snakemake@wildcards$species, "daur")

gtf <- read_gff(ifelse(exists("snakemake"), snakemake@params$gtf, "results/annotation/braker3/daur/braker/braker.gtf"))

# rename each group (gene) with species name
gtf$group <- gtf$group |> str_replace_all("g(?=\\d)",paste0(species,"_g")) |> as.factor()

# used for sanity check later
all_gene_ids <- filter(gtf, type == "gene")$group |> unique()


# trying to format these to look like a gencode gtf
# ideally, there would be a transcript_id and gene_id for each feature,
# along with type and source
# could have gene_type to specify the type of transcript (TE, mRNA, rRNA, tRNA, etc)

# fun reformats gene gtf
reformat_braker <- function(x) {
  extract_tx_id <- \(z) str_extract(z, "(?<=transcript_id \")(.*?)(?=\";)")
  extract_gene_id <- \(z) str_extract(z, "(?<=gene_id \")(.*?)(?=\";)")
  
  genes <- x |>
    filter(type == "gene") |>
    dplyr::select(source,type,gene_id=group)
  
  tx <- x |>
    filter(type == "transcript") |>
    dplyr::select(source,type,transcript_id=group) |>
    mutate(gene_id = str_remove(transcript_id, "\\..+"))
  
  exons <- x |>
    filter(type == "exon") |>
    mutate(transcript_id = extract_tx_id(group),
           gene_id = extract_gene_id(group)) |>
    dplyr::select(source,type,transcript_id,gene_id)
  
  cds <-  x |>
    filter(type == "CDS") |>
    mutate(transcript_id = extract_tx_id(group),
           gene_id = extract_gene_id(group)) |>
    dplyr::select(source,type,transcript_id,gene_id)
  
  start_codons <- x |>
    filter(type == "start_codon") |>
    mutate(transcript_id = extract_tx_id(group),
           gene_id = extract_gene_id(group)) |>
    dplyr::select(source,type,transcript_id,gene_id)
  
  stop_codon <- x |>
    filter(type == "stop_codon") |>
    mutate(transcript_id = extract_tx_id(group),
           gene_id = extract_gene_id(group)) |>
    dplyr::select(source,type,transcript_id,gene_id)
  
  introns <- x |>
    filter(type == "intron") |>
    mutate(transcript_id = extract_tx_id(group),
           gene_id = extract_gene_id(group)) |>
    dplyr::select(source,type,transcript_id,gene_id)
  
  bind_ranges(genes, tx, exons, cds, start_codons, stop_codon, introns) |> 
    mutate(gene_type = "protein_coding") |>
    sort()
}

gtf <- gtf |> reformat_braker()

# sanity checks
stopifnot(all(all_gene_ids %in% gtf$gene_id))

export(gtf,snakemake@output$gtf)