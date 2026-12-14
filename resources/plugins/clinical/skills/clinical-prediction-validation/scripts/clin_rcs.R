#!/usr/bin/env Rscript
# clin_rcs.R — Harrell's Restricted Cubic Spline (RCS) dose-response modeling
# powered by rms::rcs inside rms::cph (Cox), rms::lrm (Logistic), or rms::ols (Linear):
# formal Overall & Non-Linearity Wald chi-square tests (anova) + rms::Predict 95% CI curve.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("rms")
require_pkg("survival")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--exposure_col", dest = "exposure_col", type = "character", required = TRUE),
  list(flag = "--outcome_col", dest = "outcome_col", type = "character", required = TRUE),
  list(flag = "--model_type", dest = "model_type", type = "character", default = "auto"),
  list(flag = "--time_col", dest = "time_col", type = "character", default = NULL),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, default = NULL),
  list(flag = "--n_knots", dest = "n_knots", type = "integer", default = 4L),
  list(flag = "--ref_value", dest = "ref_value", type = "double", default = NA_real_),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Harrell Restricted Cubic Spline (RCS) dose-response regression via rms")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$clinical)
for (req_c in c(opts$exposure_col, opts$outcome_col, opts$covariates)) {
  if (!(req_c %in% colnames(df))) fail(paste0("Column '", req_c, "' not found."))
}

k_knots <- as.integer(opts$n_knots)
if (!(k_knots %in% c(3L, 4L, 5L))) fail("--n_knots must be 3, 4, or 5.")

mtype <- tolower(trimws(opts$model_type))
if (mtype == "auto") {
  if (!is.null(opts$time_col) && nzchar(opts$time_col)) {
    mtype <- "cox"
  } else {
    u_out <- unique(df[[opts$outcome_col]][!is.na(df[[opts$outcome_col]])])
    mtype <- if (length(u_out) == 2L) "logistic" else "linear"
  }
}
if (!(mtype %in% c("cox", "logistic", "linear"))) fail("--model_type must be auto, cox, logistic, or linear.")

work <- data.frame(.exposure = suppressWarnings(as.numeric(df[[opts$exposure_col]])))
cov_safe <- character(0)
if (length(opts$covariates) > 0L) {
  cov_safe <- make.names(opts$covariates, unique = TRUE)
  for (i in seq_along(opts$covariates)) {
    v <- df[[opts$covariates[[i]]]]
    num_v <- suppressWarnings(as.numeric(v))
    if (sum(!is.na(num_v)) >= 0.85 * max(1L, sum(!is.na(v))) && length(unique(num_v[!is.na(num_v)])) > 3L) {
      work[[cov_safe[[i]]]] <- num_v
    } else {
      work[[cov_safe[[i]]]] <- as.factor(trimws(as.character(v)))
    }
  }
}

if (mtype == "cox") {
  if (is.null(opts$time_col) || !(opts$time_col %in% colnames(df))) fail("--time_col is required for Cox RCS.")
  work$.time <- suppressWarnings(as.numeric(df[[opts$time_col]]))
  work$.event <- normalize_event(df[[opts$outcome_col]])
  work <- work[is.finite(work$.exposure) & is.finite(work$.time) & work$.time > 0 & !is.na(work$.event) & stats::complete.cases(work), , drop = FALSE]
} else if (mtype == "logistic") {
  work$.y <- normalize_binary(df[[opts$outcome_col]])$y
  work <- work[is.finite(work$.exposure) & !is.na(work$.y) & stats::complete.cases(work), , drop = FALSE]
} else {
  work$.y <- suppressWarnings(as.numeric(df[[opts$outcome_col]]))
  work <- work[is.finite(work$.exposure) & is.finite(work$.y) & stats::complete.cases(work), , drop = FALSE]
}

if (nrow(work) < 25L) fail(paste0("Too few complete observations for RCS modeling (n=", nrow(work), ")."))

ref_val <- if (is.finite(opts$ref_value)) opts$ref_value else stats::median(work$.exposure, na.rm = TRUE)
dd <- rms::datadist(work)
dd$limits["Adjust to", ".exposure"] <- ref_val
assign("dd", dd, envir = .GlobalEnv)
options(datadist = "dd")

rhs <- paste(c(paste0("rms::rcs(.exposure, ", k_knots, ")"), cov_safe), collapse = " + ")
if (mtype == "cox") {
  fit <- rms::cph(stats::as.formula(paste0("survival::Surv(.time, .event) ~ ", rhs)), data = work, x = TRUE, y = TRUE)
  pred <- as.data.frame(rms::Predict(fit, .exposure, fun = exp, ref.zero = TRUE))
  y_label <- "Hazard Ratio (95% CI)"
  ref_line <- 1.0
} else if (mtype == "logistic") {
  fit <- rms::lrm(stats::as.formula(paste0(".y ~ ", rhs)), data = work, x = TRUE, y = TRUE)
  pred <- as.data.frame(rms::Predict(fit, .exposure, fun = exp, ref.zero = TRUE))
  y_label <- "Odds Ratio (95% CI)"
  ref_line <- 1.0
} else {
  fit <- rms::ols(stats::as.formula(paste0(".y ~ ", rhs)), data = work, x = TRUE, y = TRUE)
  pred <- as.data.frame(rms::Predict(fit, .exposure, ref.zero = TRUE))
  y_label <- paste0("Adjusted Difference in ", opts$outcome_col, " (95% CI)")
  ref_line <- 0.0
}

an <- anova(fit)
p_overall <- signif(as.numeric(an[".exposure", "P"]), 4)
p_nonlin <- if (" Nonlinear" %in% rownames(an)) signif(as.numeric(an[" Nonlinear", "P"]), 4) else NA_real_

curve_df <- data.frame(
  exposure = round(pred$.exposure, 5),
  estimate = round(pred$yhat, 5),
  ci_low = round(pred$lower, 5),
  ci_high = round(pred$upper, 5),
  stringsAsFactors = FALSE
)
curve_tsv <- file.path(opts$output_dir, "rcs_curve.tsv")
write_tsv(curve_df, curve_tsv)

# Plot dose-response spline with 95% CI ribbon and reference marker
p <- ggplot2::ggplot(curve_df, ggplot2::aes(x = exposure, y = estimate)) +
  ggplot2::geom_hline(yintercept = ref_line, linetype = "dashed", color = "#64748b", linewidth = 0.8) +
  ggplot2::geom_vline(xintercept = ref_val, linetype = "dotted", color = "#94a3b8", linewidth = 0.8) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high), fill = "#1d6996", alpha = 0.22) +
  ggplot2::geom_line(color = "#1d6996", linewidth = 1.2) +
  ggplot2::annotate("point", x = ref_val, y = ref_line, color = "#cc503e", size = 3) +
  ggplot2::labs(
    title = paste0("Restricted Cubic Spline (", k_knots, " knots, ", toupper(mtype), "): ", opts$exposure_col),
    subtitle = paste0("P-overall = ", p_overall, " | P-nonlinear = ", p_nonlin, " | Ref = ", signif(ref_val, 4)),
    x = opts$exposure_col,
    y = y_label
  ) +
  theme_phi(base_size = 11)

fig_path <- file.path(opts$output_dir, "rcs_dose_response.png")
save_ggplot(p, fig_path, width = 7.8, height = 5.4)

art <- write_artifact(curve_tsv, "clin_rcs", "Restricted Cubic Spline Dose-Response Curve", inputs = opts$clinical,
                      parameters = list(exposure = opts$exposure_col, model_type = mtype, n_knots = k_knots, ref_value = ref_val))

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  exposure_col = opts$exposure_col,
  outcome_col = opts$outcome_col,
  model_type = mtype,
  n_complete = nrow(work),
  n_knots = k_knots,
  ref_value = signif(ref_val, 5),
  p_overall = p_overall,
  p_nonlinear = p_nonlin,
  rcs_tsv = normalizePath(curve_tsv, mustWork = FALSE),
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = list(art)
))
