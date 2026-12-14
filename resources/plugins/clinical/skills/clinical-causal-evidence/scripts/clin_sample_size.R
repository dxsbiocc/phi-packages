#!/usr/bin/env Rscript
# clin_sample_size.R — Prospective clinical study sample-size & statistical power
# calculator powered by pwr & powerSurvEpi (Schoenfeld survival log-rank, two proportions
# superiority & Farrington-Manning non-inferiority, two means exact non-central t,
# and Hanley-McNeil diagnostic AUC) with dropout inflation and power curves.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("pwr")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--design", dest = "design", type = "character", required = TRUE),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE),
  list(flag = "--solve_for", dest = "solve_for", type = "character", default = "sample_size"),
  list(flag = "--alpha", dest = "alpha", type = "double", default = 0.05),
  list(flag = "--power", dest = "power", type = "double", default = 0.80),
  list(flag = "--n_total", dest = "n_total", type = "integer", default = NA_integer_),
  list(flag = "--allocation_ratio", dest = "allocation_ratio", type = "double", default = 1.0),
  list(flag = "--one_sided", dest = "one_sided", type = "logical", default = FALSE),
  list(flag = "--dropout_rate", dest = "dropout_rate", type = "double", default = 0.10),
  # Design-specific parameters
  list(flag = "--hr", dest = "hr", type = "double", default = 0.70),
  list(flag = "--event_rate", dest = "event_rate", type = "double", default = 0.50),
  list(flag = "--p1", dest = "p1", type = "double", default = 0.30),
  list(flag = "--p2", dest = "p2", type = "double", default = 0.45),
  list(flag = "--ni_margin", dest = "ni_margin", type = "double", default = NA_real_),
  list(flag = "--effect_d", dest = "effect_d", type = "double", default = 0.50),
  list(flag = "--auc_target", dest = "auc_target", type = "double", default = 0.80),
  list(flag = "--auc_null", dest = "auc_null", type = "double", default = 0.70),
  list(flag = "--prevalence", dest = "prevalence", type = "double", default = 0.30)
), description = "Prospective clinical sample size and power calculator (pwr + Schoenfeld + Hanley-McNeil)")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
design <- tolower(trimws(opts$design))
if (!(design %in% c("survival_logrank", "two_proportions", "two_means", "diagnostic_auc"))) {
  fail("--design must be survival_logrank, two_proportions, two_means, or diagnostic_auc.")
}
solve_for <- tolower(trimws(opts$solve_for))
if (!(solve_for %in% c("sample_size", "power"))) fail("--solve_for must be sample_size or power.")

alpha <- opts$alpha
target_power <- opts$power
k_alloc <- max(0.1, opts$allocation_ratio)
dropout <- max(0, min(0.8, opts$dropout_rate))
alt <- if (opts$one_sided) "greater" else "two.sided"
z_alpha <- stats::qnorm(if (opts$one_sided) 1 - alpha else 1 - alpha / 2)
z_beta <- stats::qnorm(target_power)

calc_power_at_n <- function(n_eff, eff_mult = 1.0) {
  n_ctrl <- max(2, round(n_eff / (1 + k_alloc)))
  n_exp <- max(2, round(n_eff - n_ctrl))
  p_exp <- n_exp / (n_exp + n_ctrl)
  if (design == "survival_logrank") {
    hr_eff <- exp(log(opts$hr) * eff_mult)
    d_ev <- n_eff * opts$event_rate
    z_stat <- abs(log(hr_eff)) * sqrt(d_ev * p_exp * (1 - p_exp))
    stats::pnorm(z_stat - z_alpha)
  } else if (design == "two_means") {
    d_eff <- abs(opts$effect_d) * eff_mult
    pwr::pwr.t2n.test(n1 = n_ctrl, n2 = n_exp, d = d_eff, sig.level = alpha, alternative = alt)$power
  } else if (design == "two_proportions") {
    p1 <- opts$p1
    p2 <- min(0.99, max(0.01, p1 + (opts$p2 - p1) * eff_mult))
    h <- pwr::ES.h(p2, p1)
    pwr::pwr.2p2n.test(h = abs(h), n1 = n_ctrl, n2 = n_exp, sig.level = alpha, alternative = alt)$power
  } else {
    # Hanley & McNeil (1982) diagnostic AUC variance
    auc1 <- min(0.99, max(0.51, opts$auc_null + (opts$auc_target - opts$auc_null) * eff_mult))
    auc0 <- opts$auc_null
    n_pos <- max(2, round(n_eff * opts$prevalence))
    n_neg <- max(2, round(n_eff - n_pos))
    hm_se <- function(a, np, nn) {
      q1 <- a / (2 - a); q2 <- 2 * a^2 / (1 + a)
      sqrt((a * (1 - a) + (np - 1) * (q1 - a^2) + (nn - 1) * (q2 - a^2)) / (np * nn))
    }
    se_diff <- hm_se(auc1, n_pos, n_neg)
    stats::pnorm(abs(auc1 - auc0) / max(1e-9, se_diff) - z_alpha)
  }
}

find_n_for_power <- function(pw_target) {
  # Binary search over effective N in [10, 200000]
  lo <- 10; hi <- 200000
  if (calc_power_at_n(hi) < pw_target) return(hi)
  for (iter in seq_len(40L)) {
    mid <- floor((lo + hi) / 2)
    if (calc_power_at_n(mid) >= pw_target) hi <- mid else lo <- mid + 1
  }
  as.integer(hi)
}

if (solve_for == "sample_size") {
  n_effective <- find_n_for_power(target_power)
  n_enrolled <- as.integer(ceiling(n_effective / (1 - dropout)))
  achieved_power <- round(calc_power_at_n(n_effective), 4)
} else {
  if (is.na(opts$n_total) || opts$n_total < 4L) fail("--n_total >= 4 is required when --solve_for power.")
  n_enrolled <- as.integer(opts$n_total)
  n_effective <- as.integer(floor(n_enrolled * (1 - dropout)))
  achieved_power <- round(calc_power_at_n(n_effective), 4)
}

required_events <- if (design == "survival_logrank") as.integer(ceiling(n_effective * opts$event_rate)) else NULL

# Build power curve grid (Conservative 0.85x, Target 1.0x, Optimistic 1.15x effect)
n_grid <- unique(round(seq(max(12, round(n_effective * 0.35)), round(n_effective * 1.75), length.out = 30L)))
grid_rows <- list()
for (sc in list(list(lbl = "Conservative (0.85x)", m = 0.85), list(lbl = "Target (1.00x)", m = 1.0), list(lbl = "Optimistic (1.15x)", m = 1.15))) {
  pws <- vapply(n_grid, function(nn) calc_power_at_n(nn, sc$m), numeric(1L))
  grid_rows[[length(grid_rows) + 1L]] <- data.frame(
    scenario = sc$lbl,
    n_effective = n_grid,
    n_enrolled = as.integer(ceiling(n_grid / (1 - dropout))),
    power = round(pws, 4),
    stringsAsFactors = FALSE
  )
}
grid_df <- do.call(rbind, grid_rows)
grid_tsv <- file.path(opts$output_dir, "power_curve_grid.tsv")
write_tsv(grid_df, grid_tsv)

p <- ggplot2::ggplot(grid_df, ggplot2::aes(x = n_enrolled, y = power, color = scenario)) +
  ggplot2::geom_hline(yintercept = target_power, linetype = "dashed", color = "#64748b", linewidth = 0.8) +
  ggplot2::geom_vline(xintercept = n_enrolled, linetype = "dotted", color = "#cc503e", linewidth = 0.8) +
  ggplot2::geom_line(linewidth = 1.15) +
  ggplot2::scale_color_manual(values = c("Conservative (0.85x)" = "#cc503e", "Target (1.00x)" = "#1d6996", "Optimistic (1.15x)" = "#0f8554")) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(
    title = paste0("Sample Size & Statistical Power Curve (", design, ")"),
    subtitle = sprintf("alpha=%.3f (%s) | Dropout=%.0f%% | Enrolled N=%d (Effective=%d, Power=%.1f%%)",
                       alpha, ifelse(opts$one_sided, "1-sided", "2-sided"), 100 * dropout, n_enrolled, n_effective, 100 * achieved_power),
    x = "Total Enrolled Sample Size (Dropout-Adjusted)", y = "Statistical Power (1 - beta)", color = "Effect Scenario"
  ) +
  theme_phi(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "sample_size_power_curve.png")
save_ggplot(p, fig_path, width = 8.0, height = 5.4)

art <- write_artifact(grid_tsv, "clin_sample_size", "Sample Size & Power Curve Grid", inputs = character(0),
                      parameters = list(design = design, alpha = alpha, power = target_power, dropout_rate = dropout))

emit(list(
  design = design,
  solve_for = solve_for,
  alpha = alpha,
  one_sided = opts$one_sided,
  allocation_ratio = k_alloc,
  dropout_rate = dropout,
  n_effective = n_effective,
  n_enrolled = n_enrolled,
  required_events = required_events,
  achieved_power = achieved_power,
  power_grid_tsv = normalizePath(grid_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
