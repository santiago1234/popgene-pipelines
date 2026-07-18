#!/usr/bin/env Rscript
#
# Visualize simulated GNN results vs. migration rate, with a
# horizontal band showing where the observed (real) data falls --
# so you can read off which migration rate is compatible with what
# was actually observed.
#
# Reads the two already-consolidated, population-level tables
# produced by scripts/consolidate_gnn.py (via the
# consolidate_gnn_simulated / consolidate_gnn_observed Snakemake
# rules):
#   - simulated_combined.tsv: reference_population, proportion,
#     rate_idx, sim_rep, rate
#   - observed_combined.tsv: reference_population, proportion, rep
#
# - Points: one per simulated replicate (rate_idx x sim_rep).
# - Band: range (min-max) across observed MCMC replicates, plus a
#   dashed line at the observed mean.
# - Faceted by reference population, shared y-axis across panels.

library(tidyverse)

# ---- config ----
simulated_path <- "results/gnn/simulated_combined.tsv"
observed_path <- "results/gnn/observed_combined.tsv"
output_path <- "results/plots/gnn_vs_migration_rate.png"

# ==== load ====

sim_summary <- read_tsv(simulated_path, show_col_types = FALSE)
obs_data <- read_tsv(observed_path, show_col_types = FALSE)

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

p <- ggplot(sim_summary, aes(x = rate, y = proportion)) +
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
  facet_wrap(~ reference_population) +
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