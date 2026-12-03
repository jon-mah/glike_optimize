setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(ggplot2)
library(tidyr)
library(dplyr)
library(stringr)
library(tidyverse)

true_values_3G09 <- c(
  t1 = 848,
  t2 = 5600,
  t3 = 8800,
  N_anc = 7300,
  N_yri = 12300,
  N_ooa = 2100,
  N_ceu = 1000,
  N_chb = 510,
  gr_ceu = 0.004,
  gr_chb = 0.0055
)

CMA_data = read.csv('../Analysis/num_trees_benchmark_CMA.csv')
true_data = read.csv('../Analysis/num_trees_benchmark_true.csv')
gLike_data = read.csv('../Analysis/num_trees_benchmark_gLike.csv')

plot_data <- bind_rows(
  CMA = CMA_data,
  True = true_data,
  gLike = gLike_data,
  .id = "parameter_set"
)

ggplot(
  plot_data,
  aes(x = num_trees, y = log_likelihood, colour = parameter_set)
) +
  geom_line(linewidth = 1.2) +
  scale_colour_manual(
    values = c(CMA = "#0072B2", True = "#009E73", gLike = "#D55E00")
  ) +
  labs(
    x = "Number of trees",
    y = "Log likelihood",
    colour = "Parameter set",
    caption = "Parameters are fit to the same simulation and trees.
      All log likelihood calculations were done with the bug fix."
  ) +
  theme_classic(base_size = 14)


delta_data <- bind_rows(
  CMA = CMA_data,
  gLike = gLike_data,
  .id = "parameter_set"
) %>%
  inner_join(
    true_data %>%
      select(num_trees, true_log_likelihood = log_likelihood),
    by = "num_trees"
  ) %>%
  mutate(delta_log_P = log_likelihood - true_log_likelihood)

ggplot(
  delta_data,
  aes(x = num_trees, y = delta_log_P, colour = parameter_set)
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1.2) +
  scale_colour_manual(
    values = c(CMA = "#0072B2", gLike = "#D55E00")
  ) +
  labs(
    x = "Number of trees",
    y = expression(Delta * log(L)),
    title = 'Delta log likelihood w.r.t. true parameters',
    colour = "Parameter set",
    caption = "Parameters are fit to the same simulation and trees. 
      All log likelihood calculations were done with the bug fix."
  ) +
  theme_classic(base_size = 14)

ggplot(
  delta_data,
  aes(
    x = num_trees,
    y = delta_log_P / num_trees,
    colour = parameter_set
  )
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1.2) +
  coord_cartesian(xlim = c(10, 10000)) +
  labs(
    x = "Number of evaluated trees",
    y = expression(Delta * log(L) / n),
    colour = "Parameter set",
    title = 'Delta log likelihood per num_trees',
    caption = 'Stable line indicates roughly linear increase in log
      likelihood for all three parameter sets.'
  ) +
  theme_classic(base_size = 14)
