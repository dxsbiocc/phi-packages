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
  # Design-specific parameters (canonical tools.yaml names + legacy aliases)
  list(flag = "--hr", dest = "hr", type = "double", default = 0.70),
  list(flag = "--event_rate", dest = "event_rate", type = "double", default = NA_real_),
  list(flag = "--event_rate_ctrl", dest = "event_rate_ctrl", type = "double", default = NA_real_),
  list(flag = "--median_surv_ctrl", dest = "median_surv_ctrl", type = "double", default = NA_real_),
  list(flag = "--accrual_time", dest = "accrual_time", type = "double", default = NA_real_),
  list(flag = "--followup_time", dest = "followup_time", type = "double", default = NA_real_),
  list(flag = "--p1", dest = "p1", type = "double", default = NA_real_),
  list(flag = "--p2", dest = "p2", type = "double", default = NA_real_),
  list(flag = "--p_ctrl", dest = "p_ctrl", type = "double", default = NA_real_),
  list(flag = "--p_exp", dest = "p_exp", type = "double", default = NA_real_),
  list(flag = "--ni_margin", dest = "ni_margin", type = "double", default = NA_real_),
  list(flag = "--non_inferiority_margin", dest = "non_inferiority_margin", type = "double", default = NA_real_),
  list(flag = "--effect_d", dest = "effect_d", type = "double", default = NA_real_),
  list(flag = "--mean_diff", dest = "mean_diff", type = "double", default = NA_real_),
  list(flag = "--sd", dest = "sd", type = "double", default = NA_real_),
  list(flag = "--auc_target", dest = "auc_target", type = "double", default = 0.80),
  list(flag = "--auc_null", dest = "auc_null", type = "double", default = 0.70),
  list(flag = "--prevalence", dest = "prevalence", type = "double", default = 0.30)
), description = "Prospective clinical sample size and power calculator (pwr + Schoenfeld + Farrington-Manning + Hanley-McNeil)")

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

# Resolve canonical / alias parameters
p_ctrl_val <- if (is.finite(opts$p_ctrl)) opts$p_ctrl else if (is.finite(opts$p1)) opts$p1 else 0.30
p_exp_val <- if (is.finite(opts$p_exp)) opts$p_exp else if (is.finite(opts$p2)) opts$p2 else 0.45
ni_margin <- if (is.finite(opts$non_inferiority_margin)) opts$non_inferiority_margin else opts$ni_margin
is_non_inferiority <- (design == "two_proportions") && is.finite(ni_margin) && ni_margin > 0
if (is_non_inferiority && ni_margin >= 1.0) fail("--non_inferiority_margin / --ni_margin must be in (0, 1).")

effect_d_val <- if (is.finite(opts$mean_diff) && is.finite(opts$sd) && opts$sd > 0) {
  abs(opts$mean_diff) / opts$sd
} else if (is.finite(opts$effect_d)) {
  abs(opts$effect_d)
} else {
  0.50
}

# Resolve survival overall event probability (explicit event_rate / event_rate_ctrl or Lakatos uniform-accrual exponential)
resolve_event_rate <- function(hr_val) {
  if (is.finite(opts$median_surv_ctrl) && opts$median_surv_ctrl > 0 && is.finite(opts$followup_time) && opts$followup_time >= 0) {
    lam1 <- log(2) / opts$median_surv_ctrl
    lam2 <- lam1 * hr_val
    accr <- if (is.finite(opts$accrual_time) && opts$accrual_time > 0) opts$accrual_time else 0
    fup <- opts$followup_time
    arm_ev <- function(lam) {
      if (accr > 0) 1 - (exp(-lam * fup) - exp(-lam * (accr + fup))) / (lam * accr)
      else 1 - exp(-lam * fup)
    }
    p1_ev <- arm_ev(lam1)
    p2_ev <- arm_ev(lam2)
    return((p1_ev + k_alloc * p2_ev) / (1 + k_alloc))
  }
  if (is.finite(opts$event_rate_ctrl) && opts$event_rate_ctrl > 0 && opts$event_rate_ctrl <= 1) {
    # Convert control cumulative event probability to experimental arm under proportional hazards: S_exp = S_ctrl^HR
    s1 <- max(1e-9, 1 - opts$event_rate_ctrl)
    p2_ev <- 1 - s1^hr_val
    return((opts$event_rate_ctrl + k_alloc * p2_ev) / (1 + k_alloc))
  }
  if (is.finite(opts$event_rate) && opts$event_rate > 0 && opts$event_rate <= 1) {
    return(opts$event_rate)
  }
  0.50
}

# Exact Farrington-Manning (1990) restricted MLE under H0: p_exp - p_ctrl = -delta
farrington_manning_power <- function(p1, p2, delta, n1, n2, z_crit) {
  # Under H0: p2_tilde = p1_tilde - delta, maximize constrained binomial log-likelihood
  # Score equation for p1_tilde in (delta, 1):
  #   n1 * (p1 - p1_t) / (p1_t * (1 - p1_t)) + n2 * (p2 - (p1_t - delta)) / ((p1_t - delta) * (1 - p1_t + delta)) = 0
  eps <- 1e-8
  lo <- max(eps, delta + eps)
  hi <- 1 - eps
  if (lo >= hi) return(NA_real_)
  score_fn <- function(p1_t) {
    p2_t <- p1_t - delta
    n1 * (p1 - p1_t) / (p1_t * (1 - p1_t)) + n2 * (p2 - p2_t) / (p2_t * (1 - p2_t))
  }
  p1_rmle <- tryCatch(
    stats::uniroot(score_fn, interval = c(lo, hi), tol = 1e-10)$root,
    error = function(e) min(max((n1 * p1 + n2 * (p2 + delta)) / (n1 + n2), lo), hi)
  )
  p2_rmle <- p1_rmle - delta
  se_null <- sqrt(p1_rmle * (1 - p1_rmle) / n1 + p2_rmle * (1 - p2_rmle) / n2)
  se_alt <- sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
  if (!is.finite(se_alt) || se_alt <= 0) return(NA_real_)
  stats::pnorm(((p2 - p1 + delta) - z_crit * se_null) / se_alt)
}

alt <- if (opts$one_sided) "greater" else "two.sided"
# Non-inferiority is inherently one-sided at alpha (or alpha/2 if two-sided alpha requested)
z_alpha <- stats::qnorm(if (opts$one_sided) 1 - alpha else 1 - alpha / 2)
z_beta <- stats::qnorm(target_power)

calc_power_at_n <- function(n_eff, eff_mult = 1.0) {
  n_ctrl <- max(2, round(n_eff / (1 + k_alloc)))
  n_exp <- max(2, round(n_eff - n_ctrl))
  p_exp <- n_exp / (n_exp + n_ctrl)
  if (design == "survival_logrank") {
    hr_eff <- exp(log(opts$hr) * eff_mult)
    d_ev <- n_eff * resolve_event_rate(hr_eff)
    z_stat <- abs(log(hr_eff)) * sqrt(d_ev * p_exp * (1 - p_exp))
    if (opts$one_sided) stats::pnorm(z_stat - z_alpha)
    else stats::pnorm(z_stat - z_alpha) + stats::pnorm(-z_stat - z_alpha)
  } else if (design == "two_means") {
    d_eff <- effect_d_val * eff_mult
    pwr::pwr.t2n.test(n1 = n_ctrl, n2 = n_exp, d = d_eff, sig.level = alpha, alternative = alt)$power
  } else if (design == "two_proportions") {
    if (is_non_inferiority) {
      # Scale the effective non-inferiority margin buffer (p_exp - p_ctrl + delta) by eff_mult
      base_buf <- (p_exp_val - p_ctrl_val) + ni_margin
      if (base_buf <= 0) fail("Non-inferiority requires (p_exp - p_ctrl + non_inferiority_margin) > 0.")
      p2_eff <- min(0.99, max(0.01, p_ctrl_val - ni_margin + base_buf * eff_mult))
      farrington_manning_power(p_ctrl_val, p2_eff, ni_margin, n_ctrl, n_exp, z_alpha)
    } else {
      p1 <- p_ctrl_val
      p2 <- min(0.99, max(0.01, p1 + (p_exp_val - p1) * eff_mult))
      h <- pwr::ES.h(p2, p1)
      pwr::pwr.2p2n.test(h = abs(h), n1 = n_ctrl, n2 = n_exp, sig.level = alpha, alternative = alt)$power
    }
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
    z_auc <- abs(auc1 - auc0) / max(1e-9, se_diff)
    if (opts$one_sided) stats::pnorm(z_auc - z_alpha)
    else stats::pnorm(z_auc - z_alpha) + stats::pnorm(-z_auc - z_alpha)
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

required_events <- if (design == "survival_logrank") as.integer(ceiling(n_effective * resolve_event_rate(opts$hr))) else NULL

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
    title = paste0("Sample Size & Statistical Power Curve (", design, if (is_non_inferiority) " - Non-Inferiority" else "", ")"),
    subtitle = sprintf("alpha=%.3f (%s) | Dropout=%.0f%% | Enrolled N=%d (Effective=%d, Power=%.1f%%)",
                       alpha, ifelse(opts$one_sided, "1-sided", "2-sided"), 100 * dropout, n_enrolled, n_effective, 100 * achieved_power),
    x = "Total Enrolled Sample Size (Dropout-Adjusted)", y = "Statistical Power (1 - beta)", color = "Effect Scenario"
  ) +
  theme_phi(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")

fig_path <- file.path(opts$output_dir, "sample_size_power_curve.png")
save_ggplot(p, fig_path, width = 8.0, height = 5.4)

art <- write_artifact(grid_tsv, "clin_sample_size", "Sample Size & Power Curve Grid", inputs = character(0),
                      parameters = list(design = design, non_inferiority = is_non_inferiority,
                                        ni_margin = if (is_non_inferiority) ni_margin else NULL,
                                        alpha = alpha, power = target_power, dropout_rate = dropout))

emit(list(
  design = design,
  non_inferiority = is_non_inferiority,
  non_inferiority_margin = if (is_non_inferiority) ni_margin else NULL,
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
