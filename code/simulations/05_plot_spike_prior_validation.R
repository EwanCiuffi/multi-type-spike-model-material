# Spike prior validation: marginal distributions of individual branch spikes under
# direct simulation versus MCMC sampling from the spike prior.
# Input:  results/simulations/spike_prior/{single-type,multi-type}/*.log
# Output: figures/simulations/spike_prior_validation.png

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})
source("code/common.R")

IN_DIR <- "results/simulations/spike_prior"

# Spike columns shown, and their panel labels.
SPIKES <- list(
  `single-type` = list(files = c("sampledSpikes_SA.log", "spikesMCMC_SA.log"),
                       cols  = c(spikes.1 = "Branch 1", spikes.2 = "Branch 2", spikes.4 = "Branch 3")),
  `multi-type`  = list(files = c("sampledSpikes_multitype.log", "spikesMCMC_multitype.log"),
                       cols  = c(spikes.1 = "Branch 1, type 0", spikes.3 = "Branch 2, type 0", spikes.7 = "Branch 3, type 0",
                                 spikes.2 = "Branch 1, type 1", spikes.4 = "Branch 2, type 1", spikes.8 = "Branch 3, type 1"))
)

load_spikes <- function(model) {
  s <- SPIKES[[model]]
  map2_dfr(s$files, names(METHOD_COLOURS), function(file, method) {
    read_beast_log(file.path(IN_DIR, model, file)) |>
      select(all_of(names(s$cols))) |>
      pivot_longer(everything(), names_to = "spike", values_to = "value") |>
      mutate(method = method)
  }) |>
    mutate(spike = factor(s$cols[spike], levels = s$cols))
}

spike_panel <- function(d, ncol) {
  d <- d |> group_by(spike) |> filter(value <= quantile(value, 0.995)) |> ungroup()  # trim display tail
  ggplot(d, aes(value)) +
    geom_histogram(data = filter(d, method == "Direct simulation"), aes(y = after_stat(density), fill = method),
                   bins = 60, boundary = 0, colour = NA) +
    stat_bin(data = filter(d, method == "MCMC"), aes(y = after_stat(density), colour = method),
             geom = "step", bins = 60, boundary = 0, direction = "mid", linewidth = 0.45) +
    facet_wrap(~spike, ncol = ncol, scales = "free") +
    scale_fill_manual(values = METHOD_COLOURS, name = NULL) +
    scale_colour_manual(values = METHOD_COLOURS, name = NULL) +
    labs(x = "Latent spike", y = "Density") +
    theme_manuscript()
}

fig <- spike_panel(load_spikes("single-type"), 3) / spike_panel(load_spikes("multi-type"), 3) +
  plot_layout(heights = c(1, 2), guides = "collect") + panel_tags() &
  theme(legend.position = "bottom")
save_figure("figures/simulations/spike_prior_validation.png", fig, width = WIDTH_DOUBLE, height = 130)
