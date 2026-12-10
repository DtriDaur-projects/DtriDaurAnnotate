library(txdbmaker)
library(plyranges)

args <- commandArgs(trailingOnly = TRUE)

genes_gff <- args[1]
rrna_gff <- args[2]
trna_gff <- args[3]
te_gff <- args[4]

genes_gff <- "results/braker3/daur.braker.filt.gtf"
rrna_gff <- "results/barrnap/daur.rrna.renamed.gtf"
trna_gff <- "results/trnascan/daur.trna.renamed.gtf"
te_gff <- "../DtriDaurTransposons2/results/earlgrey-renamed/daur.repeats.gtf"
#te_gff2 <- "../DtriDaurTransposons2/results/earlgrey-renamed/daur.earlgrey.gff3"
#te_gr2 <- read_gff(te_gff2)

message("loading genes")
gene_gr <- read_gff(genes_gff)

message("loading rRNAs")
rrna_gr <- read_gff(rrna_gff)


message("loading tRNAs")
trna_gr <- read_gff(trna_gff)

# to keep satellites or no? that is the question
# keeping for now
message("loading TEs")
te_gr <- read_gff(te_gff)
te_gr$ID <- NULL # when only present in one gr, the NAs produced after binding rows yields failed txdb creation

message("combining features into GR")
gr <- bind_ranges(gene_gr,rrna_gr,trna_gr,te_gr)

message("making txdb")
txdb <- makeTxDbFromGRanges(gr)

message("saving txdb sqlite")
saveDb(txdb,args[5])