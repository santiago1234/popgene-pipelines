library(GenomicRanges)
library(magrittr)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(BSgenome.Hsapiens.UCSC.hg38)
library(rtracklayer)

# Load genomic data --------------------------------------------------------

txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
hs_genome <- BSgenome.Hsapiens.UCSC.hg38

# We want only the autosomes

autosomes <- paste0("chr", 1:22)
seqlevels(txdb) <- autosomes

# Extract intronic regions ------------------------------------------------

intrones <- intronicParts(txdb)
intrones <- intrones[width(intrones) > 3]
intrones <- reduce(intrones)
names(intrones) <- paste0('intron_', 1:length(intrones))

# Get intergenic regions for H. sapiens -----------------------------------

chrom_grngs <- as(seqinfo(txdb), "GRanges")
collapsed_tx <- reduce(transcripts(txdb))
strand(collapsed_tx) <- "*"

intergenic <- setdiff(chrom_grngs, collapsed_tx)
intergenic <- intergenic[width(intergenic) > 3]
names(intergenic) <- paste0('intergenic_', 1:length(intergenic))

# Combine intronic and intergenic regions ---------------------------------

noncoding_regions <- c(intrones, intergenic)
noncoding_regions <- reduce(noncoding_regions)

# Export the combined noncoding regions to a single BED file

export.bed(noncoding_regions, "data/regions/noncoding_regions.bed")
