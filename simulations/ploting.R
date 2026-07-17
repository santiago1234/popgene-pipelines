#!/usr/bin/env Rscript
#
# Visualize simulated GNN results vs. migration rate, with a
# horizontal band showing where the observed (real) data falls --
# so you can read off which migration rate is compatible with what
# was actually observed.
#
# - Points: one per simulated replicate (rate_idx x sim_rep), GNN
#   averaged across query nodes.
# - Band: range (min-max) across observed MCMC replicates
#   (results/gnn/observed/combined.rep*.tsv), plus a dashed line at
#   the observed mean.
# - Faceted by reference population, since GNN gives one proportion
#   per panel population.

library(tidyverse)

# ---- config ----
sim_gnn_dir <- "results/gnn/simulated"
obs_gnn_dir <- "results/gnn/observed"
rate_manifest_path <- "results/models/rate_manifest.tsv"
output_path <- "results/plots/gnn_vs_migration_rate.png"

# ---- parse rate_idx / sim_rep from filenames like "rate_0.sim_1.tsv" ----
parse_sim_filename <- function(path) {
  fname <- basename(path)
  m <- str_match(fname, "rate_(\\d+)\\.sim_(\\d+)\\.tsv")
  tibble(rate_idx = as.integer(m[, 2]), sim_rep = as.integer(m[, 3]))
}

# ---- parse rep from filenames like "combined.rep3.tsv" ----
parse_obs_filename <- function(path) {
  fname <- basename(path)
  m <- str_match(fname, "combined\\.rep(\\d+)\\.tsv")
  tibble(rep = as.integer(m[, 2]))
}

# ==== simulated side ====

sim_files <- list.files(
  sim_gnn_dir, pattern = "^rate_\\d+\\.sim_\\d+\\.tsv$", full.names = TRUE
)
stopifnot("No simulated GNN result files found" = length(sim_files) > 0)

sim_data <- map_dfr(sim_files, function(path) {
  read_tsv(path, show_col_types = FALSE) |>
    mutate(!!!parse_sim_filename(path))
})

id_cols <- c("node", "sequence_length", "rate_idx", "sim_rep")
population_cols <- setdiff(names(sim_data), id_cols)

sim_long <- sim_data |>
  pivot_longer(
    cols = all_of(population_cols),
    names_to = "reference_population",
    values_to = "proportion"
  )

# one point per simulation: average proportion across query nodes
sim_summary <- sim_long |>
  group_by(rate_idx, sim_rep, reference_population) |>
  summarize(mean_proportion = mean(proportion), .groups = "drop")

rate_manifest <- read_tsv(rate_manifest_path, show_col_types = FALSE)
sim_summary <- sim_summary |> left_join(rate_manifest, by = "rate_idx")

# ==== observed side ====

obs_files <- list.files(
  obs_gnn_dir, pattern = "^combined\\.rep\\d+\\.tsv$", full.names = TRUE
)
stopifnot("No observed combined GNN result files found" = length(obs_files) > 0)

obs_data <- map_dfr(obs_files, function(path) {
  read_tsv(path, show_col_types = FALSE) |>
    mutate(!!!parse_obs_filename(path))
})

# range + mean across MCMC replicates, per reference population
obs_summary <- obs_data |>
  group_by(reference_population) |>
  summarize(
    obs_mean = mean(proportion),
    obs_min = min(proportion),
    obs_max = max(proportion),
    .groups = "drop"
  )

# ==== plot ====

rate_range <- max(sim_summary$rate) - min(sim_summary$rate)
jitter_width <- if (rate_range > 0) rate_range * 0.02 else 0.0001

p <- ggplot(sim_summary, aes(x = rate, y = mean_proportion)) +
  geom_rect(
    data = obs_summary,
    aes(ymin = obs_min, ymax = obs_max),
    xmin = -Inf, xmax = Inf,
    inherit.aes = FALSE,
    fill = "steelblue", alpha = 0.2
  ) +
  geom_hline(
    data = obs_summary,
    aes(yintercept = obs_mean),
    color = "steelblue4", linetype = "dashed", linewidth = 0.6
  ) +
  geom_jitter(width = jitter_width, height = 0, alpha = 0.5, size = 2) +
  stat_summary(fun = mean, geom = "line", color = "firebrick", linewidth = 0.8) +
  stat_summary(fun = mean, geom = "point", color = "firebrick", size = 3) +
  facet_wrap(~ reference_population, scales = "free_y") +
  labs(
    x = "Migration rate (Loja -> NahuaWest)",
    y = "Mean GNN proportion (per simulation, averaged across query nodes)",
    title = "GNN statistic vs. migration rate: simulated vs. observed",
    subtitle = paste(
      "Black/red = simulated replicates and their mean per rate.",
      "Blue band = observed range across MCMC replicates (dashed = observed mean).",
      sep = "\n"
    )
  ) +
  theme_minimal()

dir.create(dirname(output_path), showWarnings = FALSE, recursive = TRUE)
ggsave(output_path, p, width = 8, height = 6, dpi = 150)

cat("Wrote", output_path, "\n")