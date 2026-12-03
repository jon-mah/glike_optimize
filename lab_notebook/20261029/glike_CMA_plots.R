setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

library(ggplot2)
library(tidyr)
library(dplyr)
library(stringr)
library(tidyverse)

CMA_fixed_params = read.csv('../../opt_results_CMA_ES_3G09_no_m1_kappa_10000/params.csv')
CMA_fixed_bug_params = read.csv('../../opt_results_CMA_ES_3G09_no_m1_kappa_10000_bug/params.csv')

CMA_true_params = read.csv('../../opt_results_CMA_ES_3G09_no_m1_kappa_10000_true/params.csv')
CMA_true_bug_params = read.csv('../../opt_results_CMA_ES_3G09_no_m1_kappa_10000_true_bug/params.csv')

CMA_fixed_chronological_1 = read.csv('../../Analysis/CMA_fixed_chronological_1.csv')
CMA_fixed_chronological_2 = read.csv('../../Analysis/CMA_fixed_chronological_2.csv')
CMA_fixed_chronological_3 = read.csv('../../Analysis/CMA_fixed_chronological_3.csv')
CMA_fixed_chronological_4 = read.csv('../../Analysis/CMA_fixed_chronological_4.csv')
CMA_fixed_chronological_5 = read.csv('../../Analysis/CMA_fixed_chronological_5.csv')
CMA_fixed_chronological_6 = read.csv('../../Analysis/CMA_fixed_chronological_6.csv')
CMA_fixed_chronological_7 = read.csv('../../Analysis/CMA_fixed_chronological_7.csv')
CMA_fixed_chronological_8 = read.csv('../../Analysis/CMA_fixed_chronological_8.csv')
CMA_fixed_chronological_9 = read.csv('../../Analysis/CMA_fixed_chronological_9.csv')
CMA_fixed_chronological_10 = read.csv('../../Analysis/CMA_fixed_chronological_10.csv')

CMA_fixed_bug_chronological_1 = read.csv('../../Analysis/CMA_fixed_bug_chronological_1.csv')
CMA_fixed_bug_chronological_2 = read.csv('../../Analysis/CMA_fixed_bug_chronological_2.csv')
CMA_fixed_bug_chronological_3 = read.csv('../../Analysis/CMA_fixed_bug_chronological_3.csv')
CMA_fixed_bug_chronological_4 = read.csv('../../Analysis/CMA_fixed_bug_chronological_4.csv')
CMA_fixed_bug_chronological_5 = read.csv('../../Analysis/CMA_fixed_bug_chronological_5.csv')
CMA_fixed_bug_chronological_6 = read.csv('../../Analysis/CMA_fixed_bug_chronological_6.csv')
CMA_fixed_bug_chronological_7 = read.csv('../../Analysis/CMA_fixed_bug_chronological_7.csv')
CMA_fixed_bug_chronological_8 = read.csv('../../Analysis/CMA_fixed_bug_chronological_8.csv')
CMA_fixed_bug_chronological_9 = read.csv('../../Analysis/CMA_fixed_bug_chronological_9.csv')
CMA_fixed_bug_chronological_10 = read.csv('../../Analysis/CMA_fixed_bug_chronological_10.csv')

CMA_true_chronological_1 = read.csv('../../Analysis/CMA_true_chronological_1.csv')
CMA_true_chronological_2 = read.csv('../../Analysis/CMA_true_chronological_2.csv')
CMA_true_chronological_3 = read.csv('../../Analysis/CMA_true_chronological_3.csv')
CMA_true_chronological_4 = read.csv('../../Analysis/CMA_true_chronological_4.csv')
CMA_true_chronological_5 = read.csv('../../Analysis/CMA_true_chronological_5.csv')
CMA_true_chronological_6 = read.csv('../../Analysis/CMA_true_chronological_6.csv')
CMA_true_chronological_7 = read.csv('../../Analysis/CMA_true_chronological_7.csv')
CMA_true_chronological_8 = read.csv('../../Analysis/CMA_true_chronological_8.csv')
CMA_true_chronological_9 = read.csv('../../Analysis/CMA_true_chronological_9.csv')
CMA_true_chronological_10 = read.csv('../../Analysis/CMA_true_chronological_10.csv')

CMA_true_bug_chronological_1 = read.csv('../../Analysis/CMA_true_bug_chronological_1.csv')
CMA_true_bug_chronological_2 = read.csv('../../Analysis/CMA_true_bug_chronological_2.csv')
CMA_true_bug_chronological_3 = read.csv('../../Analysis/CMA_true_bug_chronological_3.csv')
CMA_true_bug_chronological_4 = read.csv('../../Analysis/CMA_true_bug_chronological_4.csv')
CMA_true_bug_chronological_5 = read.csv('../../Analysis/CMA_true_bug_chronological_5.csv')
CMA_true_bug_chronological_6 = read.csv('../../Analysis/CMA_true_bug_chronological_6.csv')
CMA_true_bug_chronological_7 = read.csv('../../Analysis/CMA_true_bug_chronological_7.csv')
CMA_true_bug_chronological_8 = read.csv('../../Analysis/CMA_true_bug_chronological_8.csv')
CMA_true_bug_chronological_9 = read.csv('../../Analysis/CMA_true_bug_chronological_9.csv')
CMA_true_bug_chronological_10 = read.csv('../../Analysis/CMA_true_bug_chronological_10.csv')


# CMA_ES_kappa_10000_benchmarks = read.csv('../../opt_results_CMA_ES_3G09_no_m1_kappa_10000/benchmarks.csv')
# CMA_ES_kappa_20000_benchmarks = read.csv('../../opt_results_CMA_ES_3G09_no_m1_kappa_20000/benchmarks.csv')
# 
# CMA_ES_kappa_10000_params = read.csv('../../opt_results_CMA_ES_3G09_no_m1_kappa_10000/params.csv')
# CMA_ES_kappa_20000_params = read.csv('../../opt_results_CMA_ES_3G09_no_m1_kappa_20000/params.csv')
# 
# glike_kappa_10000_benchmarks = read.csv('../../opt_results_glike_3G09_no_m1_kappa_10000/benchmarks.csv')
# glike_kappa_20000_benchmarks = read.csv('../../opt_results_glike_3G09_no_m1_kappa_20000/benchmarks.csv')
# 
# glike_kappa_10000_params = read.csv('../../opt_results_glike_3G09_no_m1_kappa_10000/params.csv')
# glike_kappa_20000_params = read.csv('../../opt_results_glike_3G09_no_m1_kappa_20000/params.csv')

# Convert runtime strings such as "4h 10m 44.3s" to seconds
runtime_to_seconds <- function(x) {
  h <- as.numeric(str_extract(x, "\\d+(?:\\.\\d+)?(?=h)"))
  m <- as.numeric(str_extract(x, "\\d+(?:\\.\\d+)?(?=m)"))
  s <- as.numeric(str_extract(x, "\\d+(?:\\.\\d+)?(?=s)"))
  
  h[is.na(h)] <- 0
  m[is.na(m)] <- 0
  s[is.na(s)] <- 0
  
  h * 3600 + m * 60 + s
}

# # Combine the four benchmark data frames
# benchmarks <- bind_rows(
#   CMA_ES_kappa_10000_benchmarks %>%
#     mutate(optimizer = "CMA-ES", kappa = "10,000", runtime = runtime_to_seconds(runtime)),
# 
#   CMA_ES_kappa_20000_benchmarks %>%
#     mutate(optimizer = "CMA-ES", kappa = "20,000", runtime = runtime_to_seconds(runtime)),
# 
#   glike_kappa_10000_benchmarks %>%
#     mutate(optimizer = "gLike", kappa = "10,000", runtime = runtime_to_seconds(runtime)),
# 
#   glike_kappa_20000_benchmarks %>%
#     mutate(optimizer = "gLike", kappa = "20,000", runtime = runtime_to_seconds(runtime))
# ) %>%
#   mutate(
#     optimizer = factor(optimizer, levels = c("gLike", "CMA-ES")),
#     kappa = factor(kappa, levels = c("10,000", "20,000"))
#   )

# benchmark_long <- benchmarks %>%
#   pivot_longer(
#     cols = c(runtime, logp),
#     names_to = "metric",
#     values_to = "value"
#   ) %>%
#   mutate(
#     metric = factor(
#       metric,
#       levels = c("runtime", "logp"),
#       labels = c("Runtime", "Log-likelihood")
#     )
#   )
# 
# # Log likelihood
# ggplot(
#   benchmarks,
#   aes(x = optimizer, y = logp, fill = kappa)
# ) +
#   geom_boxplot(
#     position = position_dodge(width = 0.8),
#     outlier.shape = 21,
#     alpha = 0.8
#   ) +
#   geom_hline(
#     yintercept = -288144.1,
#     linetype = "dashed",
#     color = "red",
#     linewidth = 0.8
#   ) +
#   annotate(
#     "text",
#     x = 2,
#     y = -288144.1,
#     label = "logp_true = -288144.1",
#     color = "red",
#     hjust = 1,
#     vjust = -0.5,
#     size = 3.5
#   ) +
#   labs(
#     title = "Log-Likelihood Comparison: CMA-ES vs. gLike",
#     x = "Optimizer",
#     y = "Log-likelihood",
#     fill = expression(kappa)
#   ) +
#   ylim(-290000, -260000) +
#   theme_bw(base_size = 13) +
#   theme(
#     plot.title = element_text(face = "bold", hjust = 0.5),
#     legend.position = "top"
#   )
# 
# ggplot(
#   benchmarks,
#   aes(x = optimizer, y = logp, fill = kappa)
# ) +
#   geom_boxplot(
#     position = position_dodge(width = 0.8),
#     outlier.shape = 21,
#     alpha = 0.8
#   ) +
#   labs(
#     title = "Log-Likelihood Comparison: CMA-ES vs. gLike",
#     x = "Optimizer",
#     y = "Log-likelihood",
#     fill = expression(kappa)
#   ) +
#   theme_bw(base_size = 13) +
#   theme(
#     plot.title = element_text(face = "bold", hjust = 0.5),
#     legend.position = "top"
#   )
# 
# # Runtime comparison
# ggplot(
#   benchmarks,
#   aes(x = optimizer, y = runtime, fill = kappa)
# ) +
#   geom_boxplot(
#     position = position_dodge(width = 0.8),
#     outlier.shape = 21,
#     alpha = 0.8
#   ) +
#   labs(
#     title = "Runtime Comparison: CMA-ES vs. gLike",
#     x = "Optimizer",
#     y = "Runtime",
#     fill = expression(kappa)
#   ) +
#   theme_bw(base_size = 13) +
#   theme(
#     plot.title = element_text(face = "bold", hjust = 0.5),
#     legend.position = "top"
#   )

# # Bind params
# params <- bind_rows(
#   CMA_ES_kappa_10000_params %>%
#     mutate(optimizer = "CMA-ES", kappa = "10,000"),
# 
#   CMA_ES_kappa_20000_params %>%
#     mutate(optimizer = "CMA-ES", kappa = "20,000"),
# 
#   glike_kappa_10000_params %>%
#     mutate(optimizer = "gLike", kappa = "10,000"),
# 
#   glike_kappa_20000_params %>%
#     mutate(optimizer = "gLike", kappa = "20,000")
# ) %>%
#   mutate(
#     optimizer = factor(optimizer, levels = c("gLike", "CMA-ES")),
#     kappa = factor(kappa, levels = c("10,000", "20,000"))
#   )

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

classes <- c(
  "CMA_fixed_chronological",
  "CMA_fixed_bug_chronological",
  "CMA_true_chronological",
  "CMA_true_bug_chronological"
)

class_labels <- c(
  "Fixed",
  "Fixed + bug",
  "True",
  "True + bug"
)

# Identify the expected objects and keep those that exist.
object_index <- expand_grid(
  class = classes,
  replicate = 1:10
) %>%
  mutate(object_name = paste0(class, "_", replicate))

available <- vapply(
  object_index$object_name,
  exists,
  logical(1),
  envir = .GlobalEnv,
  inherits = FALSE
)

if (any(!available)) {
  message(
    "Objects not found: ",
    paste(object_index$object_name[!available], collapse = ", ")
  )
}

object_index <- object_index[available, ]

if (nrow(object_index) == 0L) {
  stop("None of the expected objects were found.")
}

# Combine all available replicates.
combined <- bind_rows(lapply(seq_len(nrow(object_index)), function(i) {
  dat <- get(object_index$object_name[i], envir = .GlobalEnv)

  dat %>%
    select(generation, all_of(names(true_values_3G09))) %>%
    mutate(
      class = object_index$class[i],
      replicate = object_index$replicate[i]
    )
}))

# Convert to one row per parameter, replicate, and generation.
plot_data <- combined %>%
  filter(between(generation, 0, 50)) %>%
  pivot_longer(
    cols = all_of(names(true_values_3G09)),
    names_to = "parameter",
    values_to = "estimate"
  ) %>%
  mutate(
    parameter = factor(parameter, levels = names(true_values_3G09)),
    class = factor(class, levels = classes, labels = class_labels)
  )

truth_data <- tibble(
  parameter = factor(
    names(true_values_3G09),
    levels = names(true_values_3G09)
  ),
  true_value = unname(true_values_3G09)
)

p <- ggplot(
  plot_data,
  aes(
    x = generation,
    y = estimate,
    color = class,
    group = interaction(class, replicate)
  )
) +
  geom_hline(
    data = truth_data,
    aes(yintercept = true_value),
    inherit.aes = FALSE,
    color = "red",
    linetype = "dashed",
    linewidth = 0.7
  ) +
  geom_line(alpha = 0.45, linewidth = 0.45, na.rm = TRUE) +
  # Points also show replicates with only one available generation.
  geom_point(alpha = 0.3, size = 0.5, na.rm = TRUE) +
  facet_wrap(~ parameter, scales = "free_y", ncol = 2) +
  scale_color_manual(
    values = c(
      "Fixed" = "#0072B2",
      "Fixed + bug" = "#E69F00",
      "True" = "#009E73",
      "True + bug" = "#CC79A7"
    ),
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, 50),
    breaks = seq(0, 50, 10)
  ) +
  labs(
    x = "Generation",
    y = "Parameter estimate",
    color = "Class",
    caption = "Each trajectory represents one replicate. Red dashed lines indicate true values."
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

# print(p)

for (param in names(true_values_3G09)) {

  p_param <- p +
    facet_null() +
    scale_y_log10() +
    labs(title = param)

  p_param$data <- plot_data %>%
    filter(parameter == param)

  p_param$layers[[1]]$data <- truth_data %>%
    filter(parameter == param)

  # Thicken the true-value line and replicate trajectories.
  p_param$layers[[1]]$aes_params$linewidth <- 1
  p_param$layers[[2]]$aes_params$linewidth <- 1

  print(p_param)
}

### Individual params, stacked
for (param in names(true_values_3G09)) {

  p_param <- p +
    facet_wrap(~ class, ncol = 1, drop = FALSE) +
    scale_y_log10() +
    labs(title = param) +
    theme(legend.position = "none")

  p_param$data <- plot_data %>%
    filter(parameter == param)

  # The true-value line appears in all four facets.
  p_param$layers[[1]]$data <- truth_data %>%
    filter(parameter == param)

  p_param$layers[[1]]$aes_params$linewidth <- 1
  p_param$layers[[2]]$aes_params$linewidth <- 1

  print(p_param)
}

## Likelihood
# Extract likelihood data from all available objects.
likelihood_data <- bind_rows(
  lapply(seq_len(nrow(object_index)), function(i) {
    dat <- get(object_index$object_name[i], envir = .GlobalEnv)

    dat %>%
      select(generation, log_likelihood) %>%
      mutate(
        class = object_index$class[i],
        replicate = object_index$replicate[i]
      )
  })
) %>%
  filter(between(generation, 0, 50)) %>%
  mutate(
    class = factor(class, levels = classes, labels = class_labels)
  )

# 1. All four classes overlaid.
p_likelihood <- ggplot(
  likelihood_data,
  aes(
    x = generation,
    y = log_likelihood,
    color = class,
    group = interaction(class, replicate)
  )
) +
  geom_line(linewidth = 1, alpha = 0.55, na.rm = TRUE) +
  geom_point(size = 0.5, alpha = 0.3, na.rm = TRUE) +
  scale_color_manual(
    values = c(
      "Fixed" = "#0072B2",
      "Fixed + bug" = "#E69F00",
      "True" = "#009E73",
      "True + bug" = "#CC79A7"
    ),
    drop = FALSE
  ) +
  scale_x_continuous(
    limits = c(0, 50),
    breaks = seq(0, 50, 10)
  ) +
  labs(
    title = "Log-likelihood across generations",
    x = "Generation",
    y = "Log-likelihood",
    color = "Class"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(p_likelihood)

# 2. Four vertically stacked facets with a shared y-axis scale.
p_likelihood_stacked <- p_likelihood +
  facet_wrap(~ class, ncol = 1, drop = FALSE) +
  theme(legend.position = "none")

print(p_likelihood_stacked)

pseudo_log <- scales::pseudo_log_trans(sigma = 1, base = 10)

print(
  p_likelihood +
    scale_y_continuous(trans = pseudo_log) +
    labs(y = "Log-likelihood (pseudo-log scale)")
)

print(
  p_likelihood_stacked +
    scale_y_continuous(trans = pseudo_log) +
    labs(y = "Log-likelihood (pseudo-log scale)")
)

# # Parameters available in both the true values and the estimates
# common_params <- intersect(
#   names(true_values_3G09),
#   names(params)
# )
# 
# # Report parameters that cannot be compared by name
# cat("Comparable parameters:", paste(common_params, collapse = ", "), "\n")
# cat(
#   "True parameters missing from estimates:",
#   paste(setdiff(names(true_values_3G09), names(params)), collapse = ", "),
#   "\n"
# )
# 
# params_long <- params %>%
#   select(file, NUM_TREES, optimizer, kappa, all_of(common_params)) %>%
#   pivot_longer(
#     cols = all_of(common_params),
#     names_to = "parameter",
#     values_to = "estimate"
#   ) %>%
#   mutate(
#     true_value = unname(true_values_3G09[parameter])
#   )
# 
# # Reshape and calculate percentage error
# params_long <- params %>%
#   select(file, NUM_TREES, optimizer, kappa, all_of(common_params)) %>%
#   pivot_longer(
#     cols = all_of(common_params),
#     names_to = "parameter",
#     values_to = "estimate"
#   ) %>%
#   mutate(
#     true_value = unname(true_values_3G09[parameter]),
#     percent_error = 100 * (estimate - true_value) / abs(true_value)
#   )
# 
# ggplot(
#   filter(params_long, optimizer == "gLike"),
#   aes(x = parameter, y = percent_error, fill = kappa)
# ) +
#   geom_hline(
#     yintercept = 0,
#     color = "red",
#     linetype = "dashed",
#     linewidth = 0.8
#   ) +
#   geom_boxplot(
#     position = position_dodge(width = 0.8),
#     outlier.shape = 21,
#     alpha = 0.8
#   ) +
#   labs(
#     title = "Relative Parameter Error: gLike",
#     x = "Demographic parameter",
#     y = "Error relative to true value (%)",
#     fill = expression(kappa)
#   ) +
#   theme_bw(base_size = 13) +
#   theme(
#     plot.title = element_text(face = "bold", hjust = 0.5),
#     legend.position = "top"
#   )
# 
# ggplot(
#   filter(params_long, optimizer == "CMA-ES"),
#   aes(x = parameter, y = percent_error, fill = kappa)
# ) +
#   geom_hline(
#     yintercept = 0,
#     color = "red",
#     linetype = "dashed",
#     linewidth = 0.8
#   ) +
#   geom_boxplot(
#     position = position_dodge(width = 0.8),
#     outlier.shape = 21,
#     alpha = 0.8
#   ) +
#   labs(
#     title = "Relative Parameter Error: CMA-ES",
#     x = "Demographic parameter",
#     y = "Error relative to true value (%)",
#     fill = expression(kappa)
#   ) +
#   theme_bw(base_size = 13) +
#   theme(
#     plot.title = element_text(face = "bold", hjust = 0.5),
#     legend.position = "top"
#   )
# 
# ## Load chronological data
# CMA_ES_10000_chronological_1 = read.csv('../../Analysis/CMA_ES_10000_chronological_1.csv')
# CMA_ES_10000_chronological_2 = read.csv('../../Analysis/CMA_ES_10000_chronological_2.csv')
# CMA_ES_10000_chronological_3 = read.csv('../../Analysis/CMA_ES_10000_chronological_3.csv')
# CMA_ES_10000_chronological_4 = read.csv('../../Analysis/CMA_ES_10000_chronological_4.csv')
# CMA_ES_10000_chronological_5 = read.csv('../../Analysis/CMA_ES_10000_chronological_5.csv')
# CMA_ES_10000_chronological_6 = read.csv('../../Analysis/CMA_ES_10000_chronological_6.csv')
# CMA_ES_10000_chronological_7 = read.csv('../../Analysis/CMA_ES_10000_chronological_7.csv')
# CMA_ES_10000_chronological_8 = read.csv('../../Analysis/CMA_ES_10000_chronological_8.csv')
# CMA_ES_10000_chronological_9 = read.csv('../../Analysis/CMA_ES_10000_chronological_9.csv')
# CMA_ES_10000_chronological_10 = read.csv('../../Analysis/CMA_ES_10000_chronological_10.csv')
# 
# CMA_ES_20000_chronological_1 = read.csv('../../Analysis/CMA_ES_20000_chronological_1.csv')
# CMA_ES_20000_chronological_2 = read.csv('../../Analysis/CMA_ES_20000_chronological_2.csv')
# CMA_ES_20000_chronological_3 = read.csv('../../Analysis/CMA_ES_20000_chronological_3.csv')
# CMA_ES_20000_chronological_4 = read.csv('../../Analysis/CMA_ES_20000_chronological_4.csv')
# CMA_ES_20000_chronological_5 = read.csv('../../Analysis/CMA_ES_20000_chronological_5.csv')
# CMA_ES_20000_chronological_6 = read.csv('../../Analysis/CMA_ES_20000_chronological_6.csv')
# CMA_ES_20000_chronological_7 = read.csv('../../Analysis/CMA_ES_20000_chronological_7.csv')
# CMA_ES_20000_chronological_8 = read.csv('../../Analysis/CMA_ES_20000_chronological_8.csv')
# CMA_ES_20000_chronological_9 = read.csv('../../Analysis/CMA_ES_20000_chronological_9.csv')
# CMA_ES_20000_chronological_10 = read.csv('../../Analysis/CMA_ES_20000_chronological_10.csv')
# 
# # Find all loaded chronological data frames
# chronological_names <- ls(pattern = "^CMA_ES_(10000|20000)_chronological_[0-9]+$")
# 
# # Combine them and extract kappa and replicate number from the names
# chronological <- map_dfr(chronological_names, function(nm) {
#   df <- get(nm)
# 
#   df %>%
#     mutate(
#       file = nm,
#       kappa = ifelse(grepl("^CMA_ES_10000_", nm), "10,000", "20,000"),
#       replicate = as.integer(sub(".*chronological_", "", nm))
#     )
# }) %>%
#   mutate(
#     kappa = factor(kappa, levels = c("10,000", "20,000"))
#   )
# 
# # Inspect the number of replicates per kappa
# chronological %>%
#   distinct(kappa, replicate) %>%
#   count(kappa)
# 
# # Identify parameters available in both datasets
# common_params <- intersect(names(true_values_3G09), names(chronological))
# 
# # Calculate relative error for each replicate and generation
# chronological_long <- chronological %>%
#   select(file, kappa, replicate, generation, all_of(common_params)) %>%
#   pivot_longer(
#     cols = all_of(common_params),
#     names_to = "parameter",
#     values_to = "estimate"
#   ) %>%
#   mutate(
#     true_value = unname(true_values_3G09[parameter]),
#     percent_error = 100 * (estimate - true_value) / abs(true_value)
#   )
# 
# plot_parameter_error <- function(parameter_name, kappa_value) {
# 
#   plot_data <- chronological_long %>%
#     filter(
#       parameter == parameter_name,
#       kappa == kappa_value
#     )
# 
#   ggplot(
#     plot_data,
#     aes(
#       x = factor(generation),
#       y = percent_error,
#       group = generation
#     )
#   ) +
#     geom_boxplot(
#       fill = "steelblue",
#       alpha = 0.7,
#       outlier.shape = 21,
#       na.rm = TRUE
#     ) +
#     geom_hline(
#       yintercept = 0,
#       color = "red",
#       linetype = "dashed",
#       linewidth = 0.8
#     ) +
#     labs(
#       title = paste(
#         "Relative Error:", parameter_name,
#         "| CMA-ES | Kappa =", kappa_value
#       ),
#       x = "Generation",
#       y = "Relative error (%)"
#     ) +
#     theme_bw(base_size = 12) +
#     theme(
#       plot.title = element_text(face = "bold", hjust = 0.5),
#       axis.text.x = element_text(angle = 45, hjust = 1)
#     )
# }
# 
# # Generate plots for kappa = 10,000
# for (param in common_params) {
#   print(plot_parameter_error(param, "10,000"))
# }
# 
# # Generate plots for kappa = 20,000
# for (param in common_params) {
#   print(plot_parameter_error(param, "20,000"))
# }
# 
# 
# epoch_50_CMA_10000_3 = read.csv('../20261105/CMA_kappa_10000_3.csv')
# epoch_50_CMA_20000_1 = read.csv('../20261105/CMA_kappa_20000_1.csv')
# 
# epoch_50 <- bind_rows(
#   epoch_50_CMA_10000_3 %>%
#     mutate(kappa = "10,000"),
# 
#   epoch_50_CMA_20000_1 %>%
#     mutate(kappa = "20,000")
# ) %>%
#   mutate(
#     kappa = factor(kappa, levels = c("10,000", "20,000"))
#   )
# 
# epoch_50_long <- epoch_50 %>%
#   pivot_longer(
#     cols = all_of(common_params),
#     names_to = "parameter",
#     values_to = "estimate"
#   ) %>%
#   mutate(
#     true_value = unname(true_values_3G09[parameter]),
#     percent_error = 100 * (estimate - true_value) / abs(true_value)
#   )
# 
# plot_epoch50_parameter <- function(parameter_name) {
# 
#   plot_data <- epoch_50_long %>%
#     filter(parameter == parameter_name)
# 
#   ggplot(
#     plot_data,
#     aes(
#       x = generation,
#       y = percent_error,
#       color = kappa,
#       group = kappa
#     )
#   ) +
#     geom_line(linewidth = 0.9) +
#     geom_point(size = 1.8) +
#     geom_hline(
#       yintercept = 0,
#       color = "red",
#       linetype = "dashed",
#       linewidth = 0.8
#     ) +
#     labs(
#       title = paste("Chronological Relative Error:", parameter_name),
#       subtitle = "CMA-ES — 50 epochs",
#       x = "Generation",
#       y = "Relative error (%)",
#       color = expression(kappa)
#     ) +
#     theme_bw(base_size = 13) +
#     theme(
#       plot.title = element_text(face = "bold", hjust = 0.5),
#       plot.subtitle = element_text(hjust = 0.5),
#       legend.position = "top"
#     )
# }
# 
# for (param in common_params) {
#   print(plot_epoch50_parameter(param))
# }
# 
# 
# ## Updated CMA-ES
# epoch_20_CMA_seed_4 = read.csv('../20261116/CMA_kappa_seed_4.csv')
# epoch_20_CMA_seed_7 = read.csv('../20261116/CMA_kappa_seed_7.csv')
# 
# epoch_20 <- bind_rows(
#   epoch_20_CMA_seed_4 %>%
#     mutate(seed = "4"),
# 
#   epoch_20_CMA_seed_7 %>%
#     mutate(seed = "7")
# ) %>%
#   mutate(
#     seed = factor(seed, levels = c("4", "7"))
#   )
# 
# epoch_20_long <- epoch_20 %>%
#   pivot_longer(
#     cols = all_of(common_params),
#     names_to = "parameter",
#     values_to = "estimate"
#   ) %>%
#   mutate(
#     true_value = unname(true_values_3G09[parameter]),
#     percent_error = 100 * (estimate - true_value) / abs(true_value)
#   )
# 
# plot_epoch20_parameter <- function(parameter_name) {
# 
#   plot_data <- epoch_20_long %>%
#     filter(parameter == parameter_name)
# 
#   ggplot(
#     plot_data,
#     aes(
#       x = generation,
#       y = percent_error,
#       color = seed,
#       group = seed
#     )
#   ) +
#     geom_line(linewidth = 0.9) +
#     geom_point(size = 1.8) +
#     geom_hline(
#       yintercept = 0,
#       color = "red",
#       linetype = "dashed",
#       linewidth = 0.8
#     ) +
#     labs(
#       title = paste("Chronological Relative Error:", parameter_name),
#       subtitle = "CMA-ES — 20 epochs",
#       x = "Generation",
#       y = "Relative error (%)",
#       color = expression(seed)
#     ) +
#     theme_bw(base_size = 13) +
#     theme(
#       plot.title = element_text(face = "bold", hjust = 0.5),
#       plot.subtitle = element_text(hjust = 0.5),
#       legend.position = "top"
#     )
# }
# 
# for (param in common_params) {
#   print(plot_epoch20_parameter(param))
# }

