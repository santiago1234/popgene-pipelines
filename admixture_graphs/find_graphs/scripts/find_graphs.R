#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(tidyverse)
  library(admixtools)
  library(furrr)
  library(glue)
})

# -------- Argumentos --------
option_list <- list(
  make_option("--pops", type = "character",
              help = "Lista de poblaciones separadas por comas."),
  make_option("--f2_dir", type = "character",
              help = "Directorio con los archivos f2 precomputados."),
  make_option("--outgroup", type = "character",
              help = "Outgroup."),
  make_option("--constraints_csv", type = "character",
              help = "Archivo CSV con las restricciones (columnas: pop,min,max)."),
  make_option("--out_dir", type = "character",
              help = "Directorio de salida."),
  make_option("--n_admix", type = "integer", default = 1,
              help = "Número de eventos de admixture (default: 1).")
)

opt <- parse_args(OptionParser(option_list = option_list))

# -------- Validaciones --------
stopifnot(!is.null(opt$pops), !is.null(opt$f2_dir),
          !is.null(opt$outgroup), !is.null(opt$constraints_csv),
          !is.null(opt$out_dir))

if (!dir.exists(opt$f2_dir)) stop(glue("No existe f2_dir: {opt$f2_dir}"))
if (!file.exists(opt$constraints_csv)) stop(glue("No existe constraints_csv: {opt$constraints_csv}"))
if (!dir.exists(opt$out_dir)) dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)

pops <- strsplit(opt$pops, ",", fixed = TRUE)[[1]] %>% trimws()
constraints <- read_csv(opt$constraints_csv, show_col_types = FALSE)

# -------- Cargar datos f2 --------
f2_blocks <- f2_from_precomp(opt$f2_dir, pops = pops)

# -------- Plan paralelo --------
future::plan(future::multisession, workers = 5)
options(future.globals.maxSize = 5e9)

# -------- Función por semilla --------
run_one <- function(seed) {
  set.seed(seed)
  res <- find_graphs(
    data = f2_blocks,
    outpop = opt$outgroup,
    numadmix = opt$n_admix,
    numgraphs = 220,
    stop_gen = 400,
    stop_gen2 = 50,
    plusminus_generations = 10,
    max_admix = opt$n_admix + 2,
    admix_constraints = constraints,
    return_searchtree = TRUE,
    verbose = FALSE
  )
  best <- res$models %>% slice_min(score, with_ties = FALSE)
  best$seed <- seed
  best
}

# -------- Correr en paralelo --------
seeds <- 1:5
best_per_run <- furrr::future_map_dfr(
  seeds, run_one,
  .options = furrr::furrr_options(seed = TRUE)
)

# -------- Guardar resultados --------
purrr::iwalk(best_per_run$edges, function(ed, i) {
  seed_i  <- best_per_run$seed[i]
  score_i <- best_per_run$score[i]
  gp <- plot_graph(ed) + ggtitle(glue("seed={seed_i} | score={round(score_i, 3)}"))
  ggsave(file.path(opt$out_dir, sprintf("best_graph_seed%02d.png", seed_i)),
         gp, width = 8, height = 6, dpi = 300)
  write_csv(ed, file.path(opt$out_dir, sprintf("best_graph_seed%02d_edges.csv", seed_i)))
  saveRDS(best_per_run[i, ], file.path(opt$out_dir, sprintf("best_graph_seed%02d.rds", seed_i)))
})

# -------- Refits top-10 --------
topk <- best_per_run %>% slice_min(score, n = 10)
refits <- purrr::map(topk$graph, ~ qpgraph(
  data = f2_blocks, graph = .x,
  numstart = 400, diag_f3 = 1e-4, return_fstats = TRUE
))
final_metrics <- purrr::map_dfr(refits, ~ tibble(score = .x$score,
                                                 worst_f4z = max(abs(.x$f4$z), na.rm = TRUE)))
final_metrics$seed <- topk$seed
write_csv(final_metrics, file.path(opt$out_dir, "final_metrics.csv"))

future::plan(future::sequential)

