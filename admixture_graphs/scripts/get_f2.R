library(admixtools)
library(tidyverse)

popinfo <- snakemake@input[["popinfo"]]
popinfo <- read_table(popinfo)
f2dir <- snakemake@params[["outdir"]]
pref <- snakemake@params[["prefix"]]
cores <- snakemake@threads
cores <- as.numeric(cores)

inds <- popinfo$sample
pops <- popinfo$pop

extract_f2(pref, f2dir, inds = inds, pops = pops, n_cores = cores)
system(str_c('touch ', snakemake@output))
