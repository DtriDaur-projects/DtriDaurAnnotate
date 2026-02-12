library(Biostrings)
library(tidyverse)

fl <- ifelse(exists("snakemake"),snakemake@input$fa,"results/annotation/braker3/daur/braker/braker.aa")

aa <- readAAStringSet(fl)

longest <- split(aa,str_extract(names(aa),"^.+?(?=(\\.t)|$)")) |>
  map(~{unname(.x[which.max(width(.x))])}) |>
  AAStringSetList() |> 
  unlist()

writeXStringSet(longest, snakemake@output$fa)