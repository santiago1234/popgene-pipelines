library(tidyverse)

my_theme <- theme_minimal() +
  theme(
    panel.grid = element_blank()
  )
theme_set(my_theme)

# Models: base, EasAmeSplit,EasGrowth
coalrts <- list.files('results/checks/coal_rates_model/', full.names = T, pattern = 'Top_run22') %>% 
  map_df(read_csv) %>% 
  filter(tmid_gen > 15)

points <- 
  c(
    0.5, # colonial
    5, # postagricultural
    12, # mesoamerican splits
    20, # colonization of the americas,
    55, # split EAS-EUR
    88 # out of africa
  ) * 1000 / 29


# load data coals ---------------------------------------------------------

load_coal_rates_d <- function(coal_file) {
  chain <- str_match(basename(coal_file), "chain_(\\d+)")[, 2] %>% as.integer()
  
  read_csv(coal_file, show_col_types = FALSE) %>%
    mutate(chain = chain)
}


coalrts_data <- list.files('results/checks/coal_rates_data/', full.names = T) %>% 
  map_df(load_coal_rates_d) %>% 
  filter(tmid_gen > 15)


coalrts_data %>% 
  ggplot(aes(x = tmid_gen, y = 0.5 / coal_rate_smooth)) +
  geom_step(
    aes(group = chain),
    size = 0.3,
    alpha = 0.7,
    color = 'grey'
  ) +
  geom_step(
    data = coalrts,
    color = 'steelblue'
  ) +
  geom_vline(
    xintercept = points,
    color = 'grey',
    linewidth = 0.1
  ) +
  geom_hline(yintercept = c(2100, 6000, 8000)) +
  scale_y_log10() +
  scale_x_log10(
    name   = "Time (k generations)",
    #breaks = points,
    #labels = scales::number(points / 1000, accuracy = 0.01)
  ) +
  facet_grid(~Population) +
  coord_cartesian(ylim = c(500, 150 * 1000))

ggsave('cr.png', height = 3.5, width = 12)


# plot mixe and chb model prediction --------------------------------------


# coalrts %>%
#   filter(tmid_gen > 15) %>%
#   ggplot(aes(x = tmid_gen, y = 0.5 / coal_rate_smooth, color = Population)) +
#   geom_step(
#     alpha = 0.7,
#   ) +
#   geom_vline(
#     xintercept = points,
#     linewidth = 0.1
#   ) +
#   geom_hline(yintercept = c(2100, 8000)) +
#   scale_y_log10() +
#   scale_x_log10(
#     name   = "Time (k generations)",
#     #breaks = points,
#     #labels = scales::number(points / 1000, accuracy = 0.01)
#   ) +
#   coord_cartesian(ylim = c(500, 150 * 1000))
