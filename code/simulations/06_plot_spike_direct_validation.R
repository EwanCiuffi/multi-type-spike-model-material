# Multi-type spike distribution: spikes from the exact forward simulation (step 02)
# versus spikes sampled by BEAST on the same trees (step 03).
# Input:  results/simulations/spike_direct/{truth,samples}/
# Output: figures/simulations/spike_direct_validation.png,
#         results/simulations/spike_direct/{moments_summary,moments_difference_summary}.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(rjson)
  library(patchwork)
})
source("code/common.R")

IN_DIR  <- "results/simulations/spike_direct"
IMPL_COLOURS <- c("Direct simulation" = METHOD_COLOURS[["Direct simulation"]],
                  "Model implementation" = METHOD_COLOURS[["MCMC"]])
N_TYPES <- 2

read_replicate <- function(i) {
  truth_file <- file.path(IN_DIR, "truth", paste0("vars_", i, ".json"))
  log_file   <- file.path(IN_DIR, "samples", paste0("rep_", i, ".log"))
  if (!file.exists(truth_file) || !file.exists(log_file)) return(NULL)
  exact   <- as.numeric(strsplit(fromJSON(file = truth_file)$trueSpikes, " ")[[1]])
  log     <- read_beast_log(log_file)
  sampled <- unlist(log[1, grep("^spikes\\.", names(log))])
  if (length(exact) != length(sampled)) return(NULL)
  # Root entries carry no spike. The exact export follows ape node order (root at
  # Ntip + 1); the BEAST vector has the root last. Both are dropped by position.
  n_nodes <- length(exact) / N_TYPES
  n_tips  <- (n_nodes + 1) / 2
  root_exact   <- (n_tips * N_TYPES) + seq_len(N_TYPES)
  root_sampled <- ((n_nodes - 1) * N_TYPES) + seq_len(N_TYPES)
  stopifnot(all(exact[root_exact] == 0), all(sampled[root_sampled] == 0))
  exact   <- exact[-root_exact]
  sampled <- sampled[-root_sampled]
  tibble(replicate = i, type = paste("Type", rep(seq_len(N_TYPES) - 1, length(exact) / N_TYPES)),
         exact, sampled)
}

n_trees <- length(list.files(file.path(IN_DIR, "truth"), pattern = "^vars_[0-9]+\\.json$"))
spikes <- map_dfr(seq_len(n_trees), read_replicate)
stopifnot(n_distinct(spikes$replicate) == n_trees)

moments <- spikes |>
  pivot_longer(c(exact, sampled), names_to = "method") |>
  group_by(type, method) |>
  summarise(mean = mean(value), variance = var(value), percent_zero = 100 * mean(value == 0), .groups = "drop")
write_csv(moments, file.path(IN_DIR, "moments_summary.csv"))
print(moments)
# Differences (implementation minus direct simulation) with tree-level bootstrap intervals;
# entries from one tree are dependent, so whole trees are resampled.
BOOT_B <- 2000
set.seed(1)
difference_stats <- function(d) c(mean = mean(d$sampled) - mean(d$exact),
                                  variance = var(d$sampled) - var(d$exact),
                                  percent_zero = 100 * (mean(d$sampled == 0) - mean(d$exact == 0)))
differences <- map_dfr(sort(unique(spikes$type)), function(t) {
  by_tree <- split(filter(spikes, type == t), filter(spikes, type == t)$replicate)
  draws <- replicate(BOOT_B, difference_stats(bind_rows(by_tree[sample(length(by_tree), replace = TRUE)])))
  tibble(type = t, quantity = names(draws[, 1]), estimate = difference_stats(bind_rows(by_tree)),
         lower = apply(draws, 1, quantile, 0.025), upper = apply(draws, 1, quantile, 0.975))
})
write_csv(differences, file.path(IN_DIR, "moments_difference_summary.csv"))
print(differences)

long <- spikes |>
  pivot_longer(c(exact, sampled), names_to = "method") |>
  mutate(method = recode(method, exact = "Direct simulation", sampled = "Model implementation")) |>
  group_by(type) |> filter(value <= quantile(value, 0.995)) |> ungroup()

p_hist <- ggplot(long, aes(value)) +
  geom_histogram(data = filter(long, method == "Direct simulation"), aes(y = after_stat(density), fill = method),
                 bins = 60, boundary = 0, colour = NA) +
  stat_bin(data = filter(long, method == "Model implementation"), aes(y = after_stat(density), colour = method),
           geom = "step", bins = 60, boundary = 0, direction = "mid", linewidth = 0.45) +
  facet_wrap(~type, scales = "free") +
  scale_fill_manual(values = IMPL_COLOURS, name = NULL) +
  scale_colour_manual(values = IMPL_COLOURS, name = NULL) +
  labs(x = "Spike", y = "Density") +
  theme_manuscript()

qq <- spikes |>
  group_by(type) |>
  reframe(exact = quantile(exact, ppoints(200)), sampled = quantile(sampled, ppoints(200)))

p_qq <- ggplot(qq, aes(exact, sampled)) +
  geom_abline(linetype = "22", colour = INK_SOFT, linewidth = 0.3) +
  geom_point(colour = IMPL_COLOURS[["Model implementation"]], size = 0.8) +
  facet_wrap(~type, scales = "free") +
  labs(x = "Direct simulation quantile", y = "Model implementation quantile") +
  theme_manuscript()

fig <- p_hist / p_qq + panel_tags() + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_figure("figures/simulations/spike_direct_validation.png", fig, width = WIDTH_DOUBLE * 0.75, height = 115)
