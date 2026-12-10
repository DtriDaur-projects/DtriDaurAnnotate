library(tidyverse)
library(plyranges)
library(GenomicFeatures)
library(SummarizedExperiment)
library(Rsubread)

if (exists("snakemake")) {
  txdb_fl <- snakemake@input$txdb
} else {
  txdb_fl <- "results/gene_expression/daur.txdb.sqlite"
}

# ------------------------------------------------------------------------------
# get introns for calibrating expressed/nonexpressed
# ------------------------------------------------------------------------------
txdb <- loadDb(txdb_fl)

introns_gr <- intronicParts(txdb) |>
  filter_by_non_overlaps(exonicParts(txdb)) |>
  reduce_ranges() %>%
  mutate(.,gene_id = paste0("intron_",seq_along(.)))

exons_gr <- exonsBy(txdb,by="gene") |> unlist()
exons_gr$gene_id <- names(exons_gr)

# ------------------------------------------------------------------------------
# get SAF by combining features of interest (gr above) and calibration features
# (introns not overlapping any features of interest)
# ------------------------------------------------------------------------------
gr2 <- bind_ranges(exons_gr,introns_gr)

# for testing
#gr2 <- gr2 |> head(100)

saf <- gr2 |>
  as_tibble() |>
  dplyr::select(GeneID=gene_id,Chr=seqnames,Start=start,End=end,Strand=strand)

# ------------------------------------------------------------------------------
# count
# ------------------------------------------------------------------------------

if (exists("snakemake")) {
  fl <- snakemake@input$bams
} else {
  fl <- Sys.glob("~/Downloads/sub.bam")
}

# get strand setting - these should be 2 for 'reverse', which our libraries are
rsubread_strand <- ifelse(exists("snakemake"),snakemake@params$rsubread_strand,2) |> as.numeric()

thr <- ifelse(exists("snakemake"),snakemake@threads,2)

fc <- featureCounts(fl,annot.ext = saf,
                    useMetaFeatures = T,
                    countMultiMappingReads = T, # I will control this upstream for now
                    largestOverlap = T,
                    strandSpecific = rsubread_strand,
                    primaryOnly = T,
                    isPairedEnd = T,
                    nthreads = thr,
                    )

# ------------------------------------------------------------------------------
# get counts as matrices
# -------------------------------------------------------------------------------

assay_list <- list(counts=fc$counts)

colnames(assay_list$counts) <- colnames(assay_list$counts) |> str_extract("(?<=star\\/).+(?=\\/Aligned)")

# ------------------------------------------------------------------------------
# get effective feature sizes we want to use
# -------------------------------------------------------------------------------

# Note that there isn’t a great way to think about feature lengths as it relates to TEs. 
# We can either do it by the ‘full length’ TE, but this will overestimate expression from TEs that are only present in fragments.
# on the other hand, TEs present in short fragments could look highly expressed, even though only small parts
# of the te consensus is producing RNAs. Given that we have no reason to expect full length tes are
# necessarily the most interesting, and in the interest of consistency with how I’ll estimate 
# expression with salmon (most likely, if I end up using salmon at some point (w/ terminus??), 
# I’ll use the average of all insertions for a given TE, rather than the consensus sequence length) 

avgTxLength <- bind_rows(
  transcriptLengths(txdb) |>
    as_tibble() |>
    group_by(gene_id) |>
    summarise(tx_len = mean(tx_len)) |>
    arrange(-tx_len),
  introns_gr |>
    as_tibble() |>
    dplyr::select(gene_id,tx_len = width)
) |>
  expand_grid(library=colnames(assay_list$counts)) |>
  pivot_wider(names_from = "library",values_from = "tx_len") |>
  column_to_rownames("gene_id") |>
  as.matrix()

stopifnot(rownames(assay_list$counts) %in% rownames(avgTxLength) |> all())

assay_list$avgTxLength <- avgTxLength[rownames(assay_list$counts),,drop=F]

# ------------------------------------------------------------------------------
# get assoc ranges
# -------------------------------------------------------------------------------

grl <- gr2 |>
  group_by(gene_id) |>
  reduce_ranges() %>%
  split(.,.$gene_id)

grl <- grl[rownames(assay_list$counts)]

se <- SummarizedExperiment(assays = assay_list,rowRanges = grl,metadata = c(fc[c("stat","annotation")],list(sessionInfo=sessionInfo())))

write_rds(se,snakemake@output$rds)
write_rds(fc,snakemake@output$fc)