# MCMC convergence of every empirical analysis: per-parameter combined ESS and
# Gelman-Rubin R-hat across chains (10% burn-in per chain).
# Input:  results/empirical/<analysis>/*_<seed>.log
# Output: results/empirical/<analysis>/{chain_status,convergence_diagnostics}.csv
#         results/empirical/convergence_summary.csv

suppressPackageStartupMessages({
  library(tidyverse)
  library(coda)
})
# Repository root: from the sourced file's location (Rscript, source(), RStudio), else the
# working directory, walking up to the folder that contains code/common.R
ROOT <- local({
  f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(f) && requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    f <- rstudioapi::getSourceEditorContext()$path
  d <- if (!is.null(f) && nzchar(f)) dirname(normalizePath(f)) else getwd()
  while (!file.exists(file.path(d, "code", "common.R")) && dirname(d) != d) d <- dirname(d)
  if (!file.exists(file.path(d, "code", "common.R"))) stop("Repository root not found from ", getwd())
  d
})
source(file.path(ROOT, "code/common.R"))

RESULTS_ROOT   <- file.path(ROOT, "results/empirical")
BURNIN         <- 0.10
MIN_SAMPLES    <- 5000   # post-burn-in samples a chain needs to be used
MAX_STATE      <- 3e8    # chains are analysed up to this MCMC state; keep equal to MAX_STATE in 05_combine_chains.sh
RHAT_THRESHOLD <- 1.05
ESS_THRESHOLD  <- 200

# Deterministic summaries of the sampled state (branch rates, tree, start-type posterior), not model parameters.
NON_PARAMETERS <- c("^rate\\.c:clock\\.(mean|variance|coefficientOfVariation)$",
                    "^PunctuatedClock\\.c:clock\\.ProportionOfSaltation",
                    "^SACount$",
                    "^startTypePosteriorProbsLogger\\.",
                    "^(Sample|sample|iteration)$")

assess <- function(dir) {
  logs <- sort(setdiff(list.files(dir, "_[0-9]+\\.log$", full.names = TRUE),
                       file.path(dir, "combined.log")))
  if (length(logs) == 0) return(NULL)

  chains <- purrr::map(logs, ~ tryCatch(mutate(read_beast_log(.x, BURNIN, MAX_STATE), across(everything(), as.numeric)),
                                 error = function(e) NULL))
  status <- tibble(file = basename(logs),
                   post_burnin_samples = purrr::map_int(chains, ~ if (is.null(.x)) 0L else nrow(.x)),
                   usable = post_burnin_samples >= MIN_SAMPLES)
  write_csv(status, file.path(dir, "chain_status.csv"))

  chains <- chains[status$usable]
  if (length(chains) < 2) return(list(status = status, diagnostics = tibble()))

  params <- unique(unlist(purrr::map(chains, names)))
  params <- params[!Reduce(`|`, purrr::map(NON_PARAMETERS, ~ grepl(.x, params)))]

  diagnostics <- purrr::map_dfr(params, function(p) {
    x <- chains |>
      purrr::keep(~ p %in% names(.x) && isTRUE(var(.x[[p]], na.rm = TRUE) > 0)) |>
      purrr::map(~ .x[[p]][is.finite(.x[[p]])])
    if (length(x) < 2) return(NULL)
    n <- min(lengths(x))
    tibble(parameter    = p,
           r_hat        = gelman.diag(as.mcmc.list(purrr::map(x, ~ as.mcmc(tail(.x, n)))),
                                      autoburnin = FALSE, multivariate = FALSE)$psrf[1],
           ess_combined = sum(purrr::map_dbl(x, ~ effectiveSize(as.mcmc(.x)))),
           chains_used  = length(x))
  }) |>
    mutate(converged = r_hat < RHAT_THRESHOLD, sufficient_ess = ess_combined > ESS_THRESHOLD,
           reliable = converged & sufficient_ess) |>
    arrange(desc(r_hat))

  write_csv(diagnostics, file.path(dir, "convergence_diagnostics.csv"))
  list(status = status, diagnostics = diagnostics)
}

dirs    <- list.dirs(RESULTS_ROOT, recursive = FALSE)
results <- purrr::set_names(purrr::map(dirs, assess), basename(dirs)) |> purrr::compact()

summary <- purrr::imap_dfr(results, function(r, analysis) {
  d <- r$diagnostics
  tibble(analysis,
         chains_run    = nrow(r$status),
         chains_used   = sum(r$status$usable),
         samples_used  = sum(r$status$post_burnin_samples[r$status$usable]),
         parameters    = nrow(d),
         reliable      = sum(d$reliable),
         max_r_hat     = if (nrow(d)) max(d$r_hat) else NA_real_,
         min_ess       = if (nrow(d)) min(d$ess_combined) else NA_real_)
})
write_csv(summary, file.path(RESULTS_ROOT, "convergence_summary.csv"))
print(summary)
