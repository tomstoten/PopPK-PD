## Convergence diagnostics for fit_2cpt_brms_pos (brms + cmdstanr)
## Needs: brm(..., save_warmup = TRUE) to inspect warmup. Without it, the
## warmup sections are skipped and everything post-warmup still runs.

library(brms)
library(posterior)
library(bayesplot)
library(dplyr)
library(tidyr)
library(purrr)
library(tibble)
library(ggplot2)

prior <- "Noninformative"
# prior <- "Weak"
# prior <- "Strong"

if(prior == "Noninformative"){
  fit <- fit_2cpt_noninf
}
if(prior == "Weak"){
  fit <- fit_2cpt_weak
}
if(prior == "Wtrong"){
  fit <- fit_2cpt_strong
}

n_warmup <- burnin            # from your script
n_iter   <- iter              # total iterations per chain (warmup + sampling)
out_dir  <- paste0("Code/BayesPK-Diagnostics/", prior)
dir.create(out_dir, recursive=TRUE, showWarnings = FALSE)

# Thresholds
rhat_thr <- 1.01
ess_thr  <- 400
rep_thr  <- 0.50   # fraction of consecutive identical draws => "stuck"
sd_thr   <- 0.10   # chain sd < 10% of pooled sd => "stuck"
dev_thr  <- 1.00   # chain mean > 1 pooled sd from median chain mean => "off"

color_scheme_set("viridis")

# Wrap ggsave so every PNG gets an opaque white background
ggsave <- function(..., bg = "white") ggplot2::ggsave(..., bg = bg)

## ---- 1. Pull draws ---------------------------------------------------------
all_vars  <- variables(as_draws_array(fit))
main_pars <- intersect(
  c("b_ka_Intercept", "b_f_Intercept", "b_v1_Intercept", "b_v2_Intercept",
    "b_q_Intercept", "b_CL_Intercept", "sd_ID__CL_Intercept",
    "sd_ID__v1_Intercept", "sd_ID__v2_Intercept", "dc", "dp", "sresid"),
  all_vars
)
pars <- c(main_pars, "lp__")

has_warmup <- tryCatch({
  d <- as_draws_array(fit, variable = pars, inc_warmup = TRUE)
  niterations(d) == n_iter
}, error = function(e) FALSE)

if (has_warmup) {
  d_all  <- as_draws_array(fit, variable = pars, inc_warmup = TRUE)
  d_post <- subset_draws(d_all, iteration = (n_warmup + 1):n_iter)
} else {
  warning("Warmup draws not saved. Refit with save_warmup = TRUE for warmup checks.")
  d_all  <- NULL
  d_post <- as_draws_array(fit, variable = pars)
}

## ---- 2. Summary table: estimates, MCSE, Rhat, ESS ---------------------------
tab <- summarise_draws(
  d_post,
  mean, sd, median,
  ~quantile2(.x, probs = c(0.05, 0.95)),
  mcse_mean, mcse_sd, rhat, ess_bulk, ess_tail
) |>
  mutate(
    flag = case_when(
      rhat > rhat_thr | ess_bulk < ess_thr | ess_tail < ess_thr ~ "CHECK",
      TRUE ~ "ok"
    )
  )
print(tab, n = Inf, width = Inf)
write.csv(tab, file.path(out_dir, "summary_table.csv"), row.names = FALSE)

## ---- 3. Trace plots ----------------------------------------------------------
# Post-warmup traces
p_trace <- mcmc_trace(d_post, pars = main_pars, facet_args = list(ncol = 2))
ggsave(file.path(out_dir, "trace_postwarmup.png"), p_trace, width = 10, height = 9, dpi = 150)

# Traces including warmup (warmup region shaded)
if (has_warmup) {
  p_trace_w <- mcmc_trace(d_all, pars = main_pars, n_warmup = n_warmup,
                          facet_args = list(ncol = 2))
  ggsave(file.path(out_dir, "trace_with_warmup.png"), p_trace_w, width = 10, height = 9, dpi = 150)
}

# Rank plots (more sensitive than traces for mixing problems)
p_rank <- mcmc_rank_overlay(d_post, pars = main_pars)
ggsave(file.path(out_dir, "rank_overlay.png"), p_rank, width = 10, height = 9, dpi = 150)

## ---- 4. Sampler diagnostics (divergences, treedepth, step size, energy) ------
# brms returns a stanfit (S4) even with cmdstanr, so use rstan accessors
sp <- rstan::get_sampler_params(fit$fit, inc_warmup = has_warmup)
sdiag <- imap_dfr(sp, function(m, i) {
  n <- nrow(m)
  as_tibble(m) |>
    mutate(.chain = as.integer(i),
           .iteration = if (has_warmup) seq_len(n) else n_warmup + seq_len(n))
})

np <- nuts_params(fit)  # post-warmup only
p_energy <- mcmc_nuts_energy(np)
ggsave(file.path(out_dir, "energy.png"), p_energy, width = 8, height = 5, dpi = 150)

p_pairs <- mcmc_pairs(d_post, pars = main_pars, np = np,
                      off_diag_args = list(size = 0.6, alpha = 0.4))
ggsave(file.path(out_dir, "pairs_divergences.png"), p_pairs, width = 12, height = 12, dpi = 150)

## ---- 5. Per-chain checks for degenerate / stuck chains -------------------------
max_run_identical <- function(x) {
  r <- rle(diff(x) == 0)
  if (!any(r$values)) 0L else max(r$lengths[r$values])
}

long_draws <- function(d) {
  as_draws_df(d) |>
    as_tibble() |>
    select(.chain, .iteration, all_of(pars)) |>
    pivot_longer(all_of(pars), names_to = "variable", values_to = "value")
}

chain_table <- function(d, label) {
  ld <- long_draws(d)
  per_chain <- ld |>
    group_by(variable, .chain) |>
    arrange(.iteration, .by_group = TRUE) |>
    summarise(
      phase       = label,
      mean        = mean(value),
      sd          = sd(value),
      min         = min(value),
      max         = max(value),
      n_unique    = n_distinct(value),
      frac_repeat = mean(diff(value) == 0),
      max_run     = max_run_identical(value),
      .groups     = "drop"
    )
  pooled <- ld |> group_by(variable) |>
    summarise(pooled_sd = sd(value), med_chain_mean = NA_real_, .groups = "drop")
  per_chain |>
    left_join(pooled |> select(variable, pooled_sd), by = "variable") |>
    group_by(variable) |>
    mutate(
      dev_from_median = (mean - median(mean)) / pooled_sd,
      sd_ratio        = sd / pooled_sd,
      stuck = frac_repeat > rep_thr | sd_ratio < sd_thr | abs(dev_from_median) > dev_thr
    ) |>
    ungroup()
}

chain_post <- chain_table(d_post, "post-warmup")
chain_all  <- chain_post
if (has_warmup) {
  d_warm <- subset_draws(d_all, iteration = 1:n_warmup)
  chain_all <- bind_rows(chain_table(d_warm, "warmup"), chain_post)
}
print(chain_all |> filter(stuck), n = Inf, width = Inf)
write.csv(chain_all, file.path(out_dir, "per_chain_table.csv"), row.names = FALSE)

# Sampler-level per chain summary
sdiag_post <- if (has_warmup) filter(sdiag, .iteration > n_warmup) else sdiag
chain_sampler <- sdiag_post |>
  group_by(.chain) |>
  summarise(
    stepsize        = mean(stepsize__),
    mean_accept     = mean(accept_stat__),
    mean_treedepth  = mean(treedepth__),
    frac_max_tree   = mean(treedepth__ >= 10),
    mean_leapfrog   = mean(n_leapfrog__),
    n_divergent     = sum(divergent__),
    .groups = "drop"
  )
print(chain_sampler)
write.csv(chain_sampler, file.path(out_dir, "per_chain_sampler.csv"), row.names = FALSE)

# Per-chain lp__ (a chain stuck in a bad region usually sits at a different lp__ level)
print(chain_all |> filter(variable == "lp__") |>
        select(.chain, phase, mean, sd, dev_from_median, stuck))

## ---- 6. Warmup checks -----------------------------------------------------------
if (has_warmup) {
  lp_long <- long_draws(d_all) |> filter(variable == "lp__")
  lp_target <- quantile(filter(lp_long, .iteration > n_warmup)$value, 0.25)
  
  # first iteration where a 10-draw running mean of lp__ reaches the post-warmup typical range
  reach <- lp_long |>
    group_by(.chain) |>
    arrange(.iteration, .by_group = TRUE) |>
    summarise(
      iter_reach_typical_set = {
        rm <- as.numeric(stats::filter(value, rep(1/10, 10), sides = 1))
        i <- which(rm >= lp_target)[1]
        ifelse(is.na(i), NA_integer_, i)
      },
      .groups = "drop"
    ) |>
    mutate(flag = case_when(
      is.na(iter_reach_typical_set)            ~ "NEVER reached typical set",
      iter_reach_typical_set > 0.8 * n_warmup  ~ "late (>80% of warmup)",
      TRUE                                     ~ "ok"
    ))
  print(reach)
  write.csv(reach, file.path(out_dir, "warmup_reach_typical_set.csv"), row.names = FALSE)
  
  # lp__ during warmup: full range and zoomed to the post-warmup range
  lp_rng <- range(filter(lp_long, .iteration > n_warmup)$value)
  pad <- diff(lp_rng) * 0.5
  p_lp <- ggplot(lp_long, aes(.iteration, value, color = factor(.chain))) +
    geom_line(alpha = 0.8) +
    geom_vline(xintercept = n_warmup, linetype = 2) +
    labs(x = "Iteration", y = "lp__", color = "Chain", title = "lp__ (dashed = end of warmup)")
  p_lp_zoom <- p_lp + coord_cartesian(ylim = c(lp_rng[1] - pad, lp_rng[2] + pad)) +
    labs(title = "lp__ zoomed to post-warmup range")
  ggsave(file.path(out_dir, "lp_warmup.png"), p_lp, width = 9, height = 4.5, dpi = 150)
  ggsave(file.path(out_dir, "lp_warmup_zoom.png"), p_lp_zoom, width = 9, height = 4.5, dpi = 150)
  
  # Step size / accept stat / treedepth across warmup, per chain
  p_samp <- sdiag |>
    select(.chain, .iteration, stepsize__, accept_stat__, treedepth__) |>
    pivot_longer(c(stepsize__, accept_stat__, treedepth__)) |>
    ggplot(aes(.iteration, value, color = factor(.chain))) +
    geom_line(alpha = 0.7) +
    geom_vline(xintercept = n_warmup, linetype = 2) +
    facet_wrap(~name, scales = "free_y", ncol = 1) +
    labs(x = "Iteration", y = NULL, color = "Chain")
  ggsave(file.path(out_dir, "sampler_across_warmup.png"), p_samp, width = 9, height = 8, dpi = 150)
  
  # Warmup tail vs sampling: did chains still drift in the last half of warmup?
  drift <- long_draws(d_all) |>
    filter(.iteration > n_warmup / 2) |>
    mutate(phase = if_else(.iteration <= n_warmup, "late warmup", "sampling")) |>
    group_by(variable, .chain, phase) |>
    summarise(mean = mean(value), sd = sd(value), .groups = "drop") |>
    pivot_wider(names_from = phase, values_from = c(mean, sd)) |>
    mutate(shift_in_sd = (`mean_late warmup` - mean_sampling) / sd_sampling)
  print(drift |> filter(abs(shift_in_sd) > 0.5), n = Inf)
  write.csv(drift, file.path(out_dir, "late_warmup_drift.csv"), row.names = FALSE)
}

message("Done. Outputs in ./", out_dir)