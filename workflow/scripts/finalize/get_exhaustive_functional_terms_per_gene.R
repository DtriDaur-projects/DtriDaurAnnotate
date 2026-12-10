library(tidyverse)
library(GO.db)
library(org.Dm.eg.db)
library(AnnotationDbi)

# script assigns functional terms to each gene based on our interproscan results
# and go terms associated with each gene's closest dmel gene

tab <- ifelse(exists("snakemake"),snakemake@input$table,"results/main_table/daur.all_genes.main_table.tsv.gz") |> 
  read_tsv()

tab |>
  mutate(mmseqs_in_dmel_orthologs=map2_lgl(mmseqs_gene_symbol,dmel_orthogroup_members,~str_detect(.y,.x))) |>
  filter(!mmseqs_in_dmel_orthologs & !is.na(mmseqs_gene_symbol) & !is.na(dmel_orthogroup_members))
# ------------------------------------------------------------------------------
# go terms based on closest dmel genes
# ------------------------------------------------------------------------------

go_by_dmel <- AnnotationDbi::select(org.Dm.eg.db, keys = tab$mmseqs_gene_symbol, keytype = "SYMBOL", columns = c("GO")) |>
  as_tibble() |>
  dplyr::select(-EVIDENCE,-ONTOLOGY) |>
  dplyr::rename(mmseqs_gene_symbol = SYMBOL) |>
  distinct()

go_by_dmel <- dplyr::select(tab,gene_id,mmseqs_gene_symbol) |>
  left_join(go_by_dmel,by="mmseqs_gene_symbol") |>
  dplyr::select(GO,gene_id) |>
  drop_na()

# ------------------------------------------------------------------------------
# interproscan
# ------------------------------------------------------------------------------

# https://interproscan-docs.readthedocs.io/en/latest/OutputFormats.html#tab-separated-values-format-tsv
cn <- c("gene_id",
        "seq_md5",
        "seq_len",
        "analysis",
        "sig_acc",
        "sig_desc",
        "start",
        "stop",
        "eval",
        "status",
        "date",
        "ip_acc",
        "ip_desc",
        "GO",
        "path")

fa_dir <- ifelse(exists("snakemake"),snakemake@input$interproscan,"results/interproscan/daur/output/")
fa_fl <- sprintf("%s/peptides.fa.tsv",fa_dir)

fa <- read_tsv(fa_fl,col_names = cn)

go_by_ips <- fa |> 
  filter(status) |>
  filter(GO!="-") |>
  dplyr::select(gene_id,GO) |>
  mutate(GO = str_remove_all(GO,"\\(.+?\\)(?=(\\||$))")) |>
  mutate(GO = str_split(GO,"\\|")) |>
  unnest(GO) |>
  mutate(gene_id = str_remove(gene_id,"\\.t.+")) |>
  dplyr::select(GO,gene_id) |>
  distinct()

# ------------------------------------------------------------------------------
# combine
# ------------------------------------------------------------------------------

df <- bind_rows(mmseqs_dmel_match=go_by_dmel,ips=go_by_ips,.id="assignment_via") |> 
  distinct()

term_lkup <- AnnotationDbi::select(GO.db,columns = c("GOID","TERM","ONTOLOGY","DEFINITION"),keys = keys(GO.db)) |> as_tibble()
term2name <- dplyr::select(term_lkup,GO=GOID,TERM,ONTOLOGY)

df <- left_join(df,term2name,by="GO")

write_tsv(df,snakemake@output$tsv)

