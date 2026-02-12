library(pafr)
library(tidyverse)

p <- read_paf(ifelse(exists("snakemake"),snakemake@input$paf,"results/qc/minimap2-asm2asm/dtri_vs_prior.paf"))

#p1 <- filter_secondary_alignments(p) |>
#  mutate(across(c("tname","qname"),~str_extract(.x,"((?<=Muller_)|(?<=scaffold_)).+$|HiC.+")))

muller_t <- sort(unique(p$tname[grepl("Muller",p$tname)]))
y_t <- sort(unique(p$tname[grepl("Y_",p$tname)]))
other_t <- sort(unique(p$tname[!grepl("Y_",p$tname) & !grepl("Muller",p$tname)]))

muller_q <- sort(unique(p$qname[grepl("Muller",p$qname)]))
y_q <- sort(unique(p$qname[grepl("Y_",p$qname)]))
other_q <- sort(unique(p$qname[!grepl("Y_",p$qname) & !grepl("Muller",p$qname)]))

o <- list(c(muller_q,y_q,other_q),
     c(muller_t,y_t,other_t))

pdf(snakemake@output$pdf)

dotplot(p,label_seqs=T,ylab = "prior ONT assembly",order_by = "provided",ordering = o) + 
  theme_bw() +
  coord_fixed() +
  scale_x_continuous(expand=expansion(mult=c(0.025,0.025))) +
  xlab("Hifi assembly") +
  ylab("prior ONT assembly")

dev.off()