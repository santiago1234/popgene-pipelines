#!/usr/bin/env Rscript

# Load required libraries
suppressPackageStartupMessages({
  library(tidyverse)
  library(scales)
  library(ggplot2)
})

# Parse command-line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: ./plot_haplotypes.R <hap_0.bed> <hap_1.bed>")
}

# Extract file names
hap_0_file <- args[1]
hap_1_file <- args[2]

# Derive base name for output files
base_name <- str_replace(hap_0_file, "_0.bed$", "") %>% 
  basename()

# Read input files
hap_0 <- read_tsv(hap_0_file, col_types = cols()) %>% mutate(Haplotype = 'A')
hap_1 <- read_tsv(hap_1_file, col_types = cols()) %>% mutate(Haplotype = 'B')

# Combine data
individual <- bind_rows(hap_0, hap_1)

# Define custom functions for y-axis limits
limit_y_max <- function(haplo) ifelse(haplo == "A", Inf, 0.5)
limit_y_min <- function(haplo) ifelse(haplo == "A", 0.5, -Inf)

# Load chromosome sizes (GRCh38)
chromosome <- c(1:22)
c_size <- c(249250621, 243199373, 198022430, 191154276, 180915260, 
            171115067, 159138663, 146364023, 141213431, 135534747, 
            135006516, 133851895, 115169878, 107349540, 102531392, 
            90354753, 81195210, 78077248, 63025520, 59128983, 
            51304566, 48129895)

chr_sizes <- tibble(chm = chromosome, epos = c_size) %>%
  mutate(spos = 1)

# Centromere positions
midpoint <- c(122750000, 92500000, 90500000, 50500000, 47500000, 
              59500000, 59500000, 45500000, 49500000, 40500000, 
              53500000, 35000000, 17000000, 16000000, 18000000, 
              36500000, 24000000, 16500000, 25500000, 27000000, 
              11000000, 11000000)

centromere_positions <- tibble(chm = chromosome, midpoint = midpoint)

# Process data
individual <- individual %>%
  mutate(
    ymin_haplo = map_dbl(Haplotype, limit_y_min),
    ymax_haplo = map_dbl(Haplotype, limit_y_max),
    chm = str_replace(chm, 'chr', '') %>% as.numeric()
  )

# Generate chromosome sizes per haplotype
haplo <- tibble(Haplotype = c('A', 'B'))
chr_sizes <- crossing(chr_sizes, haplo) %>%
  mutate(
    ymin_haplo = map_dbl(Haplotype, limit_y_min),
    ymax_haplo = map_dbl(Haplotype, limit_y_max)
  )

# Create plot
p <- ggplot(individual, aes(x = spos)) +
  geom_rect(
    data = chr_sizes,
    aes(xmin = spos, xmax = epos, ymin = ymin_haplo, ymax = ymax_haplo),
    fill = 'grey', color = 'black', size = 1/7
  ) +
  geom_rect(
    aes(xmin = spos, xmax = epos, ymin = ymin_haplo, ymax = ymax_haplo, fill = ancestry)
  ) +
  geom_vline(
    data = centromere_positions,
    aes(xintercept = midpoint),
    color = 'grey', linewidth = 1
  ) +
  scale_fill_viridis_d() +
  scale_x_continuous(
    expand = c(0, 0),
    breaks = c(10, 50, 100, 200) * 1e6,
    labels = label_number(scale = 1e-6, suffix = "Mb")
  ) +
  facet_grid(chm ~ ., switch = "y") +
  theme(
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    strip.text.y = element_text(angle = 0),
    panel.background = element_blank(),
    legend.position.inside = c(.8, .2),
    panel.spacing = unit(0.3, "lines")
  ) +
  labs(
    subtitle = base_name
  )

# Save the plot
ggsave(paste0(base_name, ".pdf"), plot = p, width = 7, height = 7, units = "in", dpi = 300)
ggsave(paste0(base_name, ".png"), plot = p, width = 7, height = 7, units = "in", dpi = 300)
