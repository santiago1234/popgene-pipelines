library(tidyverse)

my_theme <- theme_minimal() +
  theme(
    panel.grid = element_blank()
  )
theme_set(my_theme)

# Models: base, EasAmeSplit,EasGrowth
coalrts <- list.files('results/checks/sfs_model/', full.names = T, pattern = 'Top_run6') %>% 
  map_df(read_csv) 


coalrts <- coalrts %>% 
  filter(!k %in%  c(min(k), max(k))) %>% 
  group_by(Population) %>% 
  mutate(
    relative_p = sfs / sum(sfs)
  )
# load data coals ---------------------------------------------------------

load_coal_sfs_d <- function(coal_file) {
  chain <- str_match(basename(coal_file), "chain_(\\d+)")[, 2] %>% as.integer()
  
  read_csv(coal_file, show_col_types = FALSE) %>%
    mutate(chain = chain)
}


sfs_data <- list.files('results/checks/sfs_data/', full.names = T) %>% 
  map_df(load_coal_sfs_d) 

sfs_data <- sfs_data %>% 
  filter(!k %in%  c(min(k), max(k))) %>% 
  group_by(Population, chain) %>% 
  mutate(
    relative_p = sfs / sum(sfs)
  )


sfs_data %>% 
  ggplot(aes(x = k, y = relative_p)) +
  geom_point(shape = 1, color = '#1874CD') +
  geom_point(data = coalrts, color = '#FFC125', shape = 20, size = 1) +
  geom_line(data = coalrts, color = '#FFC125') +
  scale_y_log10() +
  facet_wrap(~Population, space = 'free_x', scale = 'free_x')
