library(tidyverse)
library(plyranges)
library(GenomicFeatures)
library(SummarizedExperiment)


if (exists("snakemake")) {
  fl <- snakemake@input$cts
} else {
  fl <- Sys.glob("results/gene_expression/star/daur-*/ReadsPerGene.out.tab")
}

names(fl) <- str_extract(fl,"(?<=star\\/).+(?=\\/ReadsPer)") |> str_replace_all("-","_")

ct_dfs <- map(fl,~{
  read_tsv(.x,col_names = c("gene_id","unstranded","antisense","sense"),comment = "N_")
})

# ------------------------------------------------------------------------------
# import counts to matrices
# -------------------------------------------------------------------------------
# note that because star only assigns unambiguously, and because some reads are
# ambig/unambig depending on which strand is considered, unstranded might
# be less than the sum of sense and antisense
assay_list <- list(counts="sense",antisense="antisense",unstranded="unstranded") |>
  map(~{
    col <- .x
    imap(ct_dfs,~{
      nn <- .y
      dplyr::select(.x,gene_id,!!nn := !!col)
      }) |>
      purrr::reduce(full_join,by="gene_id") |>
      column_to_rownames("gene_id") |>
      as.matrix()
  })

stopifnot(all(rownames(assay_list$counts) ==  rownames(assay_list$antisense)))
stopifnot(all(rownames(assay_list$counts) ==  rownames(assay_list$unstranded)))

# ------------------------------------------------------------------------------
# get assoc ranges
# -------------------------------------------------------------------------------

gtf <- makeTxDbFromGFF(ifelse(exists("snakemake"),
                              snakemake@input$gtf,
                              "results/y_linked_genes/distant_miniprot/daur.miniprot_vs_masked.gffcompare.best_match_per_xloc.annotated.gtf"))

feature_type <- ifelse(exists("snakemake"),snakemake@params$feature_type,"CDS")

if (feature_type == "exons") {
  grl <- exonsBy(gtf,"gene")
} else if (feature_type == "CDS") {
  grl <- cdsBy(gtf,"gene")
} else {
  stop()
}

grl <- grl[rownames(assay_list$counts)]

grl <- grl |> map(reduce_ranges) |> GRangesList()

se <- SummarizedExperiment(assays = assay_list,rowRanges = grl)

write_rds(se,snakemake@output$rds)
