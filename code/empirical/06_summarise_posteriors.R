# Posterior summaries for every empirical analysis: per-type medians and 95% HPD
# intervals, High-vs-Low contrasts (spike-mean ratio; turnover and net
# diversification differences) with P(High > Low), and the proportion of
# evolutionary distance due to spikes.
# Input:  results/empirical/<analysis>/combined.log
# Output: results/empirical/{posterior_summary,contrast_summary,saltation_summary}.csv

source("code/empirical/analyses.R")

summarise_x <- function(x) {
  h <- hpd(x)
  tibble(median = median(x), hpd_lo = h[1], hpd_hi = h[2])
}

contrasts_for <- function(draws, k) {
  wide  <- pivot_wider(draws, names_from = type, values_from = value)
  pairs <- if (k == 3) list(c("High", "Low"), c("Medium", "Low"), c("High", "Medium")) else list(c("High", "Low"))
  map_dfr(pairs, function(p) {
    wide |>
      filter(parameter == "spike_mean" | identical(p, c("High", "Low"))) |>
      group_by(parameter) |>
      reframe(
        contrast = paste(p, collapse = if (first(parameter) == "spike_mean") "/" else " - "),
        summarise_x(if (first(parameter) == "spike_mean") .data[[p[1]]] / .data[[p[2]]] else .data[[p[1]]] - .data[[p[2]]]),
        p_greater = mean(.data[[p[1]]] > .data[[p[2]]])
      )
  })
}

results <- pmap(ANALYSES, function(analysis, label, group, k) {
  message("Summarising ", analysis)
  draws <- load_draws(analysis, k)
  list(
    per_type  = draws |> group_by(parameter, type) |> reframe(summarise_x(value)) |> mutate(analysis, .before = 1),
    contrasts = contrasts_for(draws, k) |> mutate(analysis, .before = 1)
  )
})

posterior_summary <- map_dfr(results, "per_type")
contrast_summary  <- map_dfr(results, "contrasts")

# Proportion of total distance due to spikes, overall and by type of spike
saltation_summary <- pmap_dfr(ANALYSES, function(analysis, label, group, k) {
  path <- file.path("results/empirical", analysis, "combined.log")
  cols <- grep("ProportionOfSaltation", names(fread(path, nrows = 0, skip = "Sample")), value = TRUE)
  if (length(cols) == 0 || analysis %in% NO_SPIKES) return(NULL)
  d <- fread(path, skip = "Sample", select = cols)
  types <- TYPES[[as.character(k)]]
  map_dfr(cols, function(col) {
    type_nr <- str_match(col, "_type(\\d+)$")[, 2]
    tibble(analysis, component = if (is.na(type_nr)) "Total" else types[as.integer(type_nr) + 1],
           summarise_x(d[[col]]))
  })
})

write_csv(posterior_summary, "results/empirical/posterior_summary.csv")
write_csv(saltation_summary, "results/empirical/saltation_summary.csv")
write_csv(contrast_summary,  "results/empirical/contrast_summary.csv")
print(contrast_summary, n = Inf, width = Inf)
