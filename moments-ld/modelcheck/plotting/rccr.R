library(tidyverse)


my_theme <- theme_minimal() +
  theme(
    panel.grid = element_blank()
  )
theme_set(my_theme)

rccrs <- list.files('results/checks/rccr_rates_model/', full.names = T, pattern = 'TwoStage_run0_') %>% 
  map_df(read_csv) %>% 
  mutate(
    poppair = paste(popA, '-', popB)
  )


iso_fit <- function(tmid, rcc_smooth) {
  # Isotonic regression fit (monotone non-decreasing) of rcc_smooth vs increasing tmid.
  # Returns a vector aligned to the original order (keeps NA where x/y are non-finite).
  
  stopifnot(length(tmid) == length(rcc_smooth))
  
  ord <- order(tmid)
  x <- tmid[ord]
  y <- rcc_smooth[ord]
  
  cc <- complete.cases(x, y)
  
  y_iso <- rep(NA_real_, length(y))
  if (sum(cc) >= 2) {
    fit <- isoreg(x = x[cc], y = y[cc])
    y_iso[cc] <- fit$yf
  }
  
  out <- rep(NA_real_, length(y))
  out[ord] <- y_iso
  out
}


rccrs <- rccrs %>%
  group_by(poppair) %>%
  arrange(tmid_gen, .by_group = TRUE) %>%
  mutate(
    RCCR_iso = iso_fit(tmid_gen, RCCR_smooth)
  ) %>%
  ungroup()



# load data coals ---------------------------------------------------------

load_coal_rates_d <- function(coal_file) {
  chain <- str_match(basename(coal_file), "chain_(\\d+)")[, 2] %>% as.integer()
  
  read_csv(coal_file, show_col_types = FALSE) %>%
    mutate(chain = chain)
}


coalrts_data <- list.files('results/checks/rccr_rates_data/', full.names = T) %>% 
  map_df(load_coal_rates_d) %>% 
  mutate(
    poppair = paste(popA, '-', popB)
  )




# coalrts_data %>%
#   ggplot(aes(x = tmid_gen, y = RCCR_smooth, color = poppair)) +
#   geom_step(
#     aes(group = interaction(chain, poppair)),
#     size = 0.3,
#     alpha = 0.7,
#   ) +
#   geom_vline(
#     xintercept = points,
#     color = 'grey',
#     linetype = 2
#   ) +
#   #scale_x_log10() +
#   scale_y_log10() +
#   coord_cartesian(xlim = c(15, 1000)) +
#   facet_grid(~poppair)

points <- 
  c(
    0.5, # colonial
    5, # postagricultural
    12, # mesoamerican splits
    20, # colonization of the americas,
    55, # split EAS-EUR
    88 # out of africa
  ) * 1000 / 29


coalrts_data %>% 
  ggplot(aes(x = tmid_gen, y = RCCR_smooth)) +
  geom_vline(
    xintercept = points,
    color = 'grey',
    linewidth = 0.1
  ) +
  geom_hline(
    yintercept = 0.5,
    color = 'grey',
    linewidth = 0.1
  ) +
  geom_step(
    aes(group = chain),
    size = 0.3,
    alpha = 0.7,
    color = 'grey'
  ) +
  geom_step(
    data = rccrs,
    aes(y = RCCR_iso),
    color = 'steelblue',
    alpha = 0.7,
    size = 1
  ) +
  geom_vline(xintercept = c(13000 / 29, 10000 / 29), color = 'red', size = 0.1) +
  scale_x_sqrt(
    name   = "Time (k generations)",
    #breaks = points,
    #labels = scales::number(points / 1000, accuracy = 0.01)
  ) +
  scale_y_sqrt() +
  facet_grid(~poppair) +
  coord_cartesian(xlim = c(0, 4 * 1000))

ggsave('rccr.png', height = 2.5, width = 10)
