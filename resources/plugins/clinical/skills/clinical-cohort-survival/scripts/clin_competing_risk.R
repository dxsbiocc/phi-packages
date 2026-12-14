#!/usr/bin/env Rscript
# clin_competing_risk.R — Competing risks survival analysis powered by cmprsk:
# Aalen-Johansen Cumulative Incidence Functions (cmprsk::cuminc), Gray's k-sample test,
# naive 1-KM overestimation bias quantification, and Fine-Gray subdistribution hazard
# regression (cmprsk::crr) with publication-grade CIF plot.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("cmprsk")
require_pkg("survival")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--time_col", dest = "time_col", type = "character", required = TRUE),
  list(flag = "--status_col", dest = "status_col", type = "character", required = TRUE),
  list(flag = "--primary_code", dest = "primary_code", type = "character", default = "1"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--covariates", dest = "covariates", type = "character", multi = TRUE, default = NULL),
  list(flag = "--landmarks", dest = "landmarks", type = "character", multi = TRUE, default = NULL),
  list(flag = "--time_label", dest = "time_label", type = "character", default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Competing risks CIF (Gray test) and Fine-Gray regression via cmprsk")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$clinical)
if (!(opts$time_col %in% colnames(df))) fail(paste0("time_col '", opts$time_col, "' not found."))
if (!(opts$status_col %in% colnames(df))) fail(paste0("status_col '", opts$status_col, "' not found."))

df$.time <- suppressWarnings(as.numeric(df[[opts$time_col]]))
raw_st <- trimws(as.character(df[[opts$status_col]]))
p_code <- trimws(as.character(opts$primary_code))
# Map status: 0/censored -> 0, primary_code -> 1, any other non-zero -> 2 (competing)
df$.fstatus <- ifelse(
  is.na(raw_st) | !nzchar(raw_st), NA_integer_,
  ifelse(tolower(raw_st) %in% c("0", "censored", "alive", "none"), 0L,
  ifelse(raw_st == p_code, 1L, 2L))
)
df <- df[!is.na(df$.time) & is.finite(df$.time) & df$.time > 0 & !is.na(df$.fstatus), , drop = FALSE]

n_primary <- sum(df$.fstatus == 1L)
n_competing <- sum(df$.fstatus == 2L)
n_censored <- sum(df$.fstatus == 0L)
if (n_primary < 3L) fail(paste0("Too few primary events (n=", n_primary, ") for competing risks analysis."))

warnings_out <- character(0)
if (n_competing == 0L) {
  warnings_out <- c(warnings_out, "Zero competing events detected; standard Kaplan-Meier and Cox PH are equivalent to CIF and Fine-Gray.")
}

has_group <- !is.null(opts$group_col) && nzchar(opts$group_col)
if (has_group) {
  if (!(opts$group_col %in% colnames(df))) fail(paste0("group_col '", opts$group_col, "' not found."))
  df <- df[!is.na(df[[opts$group_col]]) & nzchar(trimws(as.character(df[[opts$group_col]]))), , drop = FALSE]
  df$.group <- as.factor(trimws(as.character(df[[opts$group_col]])))
}

# 1. Aalen-Johansen CIF & Gray's test via cmprsk::cuminc
ci_fit <- if (has_group) {
  cmprsk::cuminc(ftime = df$.time, fstatus = df$.fstatus, group = df$.group, cencode = 0L)
} else {
  cmprsk::cuminc(ftime = df$.time, fstatus = df$.fstatus, cencode = 0L)
}

gray_p_primary <- if (has_group && !is.null(ci_fit$Tests) && "1" %in% rownames(ci_fit$Tests)) {
  signif(as.numeric(ci_fit$Tests["1", "pv"]), 4)
} else NULL
gray_p_competing <- if (has_group && !is.null(ci_fit$Tests) && "2" %in% rownames(ci_fit$Tests)) {
  signif(as.numeric(ci_fit$Tests["2", "pv"]), 4)
} else NULL

# Extract CIF curves into tidy table
curve_names <- setdiff(names(ci_fit), "Tests")
cif_rows <- lapply(curve_names, function(nm) {
  obj <- ci_fit[[nm]]
  parts <- strsplit(nm, " ", fixed = TRUE)[[1L]]
  ev_code <- tail(parts, 1L)
  grp <- if (length(parts) > 1L) paste(head(parts, -1L), collapse = " ") else "Overall"
  se <- sqrt(pmax(0, obj$var))
  data.frame(
    group = grp,
    event_type = ifelse(ev_code == "1", "Primary", "Competing"),
    time = obj$time,
    cif = round(obj$est, 5),
    ci_low = round(pmax(0, obj$est - 1.96 * se), 5),
    ci_high = round(pmin(1, obj$est + 1.96 * se), 5),
    stringsAsFactors = FALSE
  )
})
cif_df <- do.call(rbind, cif_rows)
cif_tsv <- file.path(opts$output_dir, "competing_risk_cif.tsv")
write_tsv(cif_df, cif_tsv)

# Quantify naive 1 - KM overestimation bias on overall primary event at max/landmark time
km_naive <- survival::survfit(survival::Surv(df$.time, as.integer(df$.fstatus == 1L)) ~ 1)
t_eval <- stats::quantile(df$.time, probs = 0.75, na.rm = TRUE)
km_fail_est <- 1 - summary(km_naive, times = t_eval, extend = TRUE)$surv
ci_overall <- cmprsk::cuminc(ftime = df$.time, fstatus = df$.fstatus, cencode = 0L)
cif_at_t <- approx(ci_overall[["1 1"]]$time, ci_overall[["1 1"]]$est, xout = t_eval, method = "constant", rule = 2)$y
naive_bias <- round(as.numeric(km_fail_est - cif_at_t), 4)

# 2. Optional Fine-Gray subdistribution hazard regression (cmprsk::crr)
fg_df <- NULL
fg_tsv <- NULL
if (length(opts$covariates) > 0L) {
  miss_c <- setdiff(opts$covariates, colnames(df))
  if (length(miss_c) > 0L) fail(paste0("Covariates not found: ", paste(miss_c, collapse = ", ")))
  sub_fg <- df[stats::complete.cases(df[, c(".time", ".fstatus", opts$covariates), drop = FALSE]), , drop = FALSE]
  for (cv in opts$covariates) {
    num_v <- suppressWarnings(as.numeric(sub_fg[[cv]]))
    if (sum(!is.na(num_v)) >= 0.85 * nrow(sub_fg) && length(unique(num_v[!is.na(num_v)])) > 2L) {
      sub_fg[[cv]] <- num_v
    } else {
      sub_fg[[cv]] <- as.factor(trimws(as.character(sub_fg[[cv]])))
    }
  }
  fml <- stats::as.formula(paste0("~ ", paste(paste0("`", opts$covariates, "`"), collapse = " + ")))
  cov_mat <- stats::model.matrix(fml, data = sub_fg)[, -1L, drop = FALSE]
  fg_fit <- cmprsk::crr(ftime = sub_fg$.time, fstatus = sub_fg$.fstatus, cov1 = cov_mat, failcode = 1L, cencode = 0L)
  sm <- summary(fg_fit)
  fg_df <- data.frame(
    term = rownames(sm$coef),
    coef = round(sm$coef[, "coef"], 5),
    se = round(sm$coef[, "se(coef)"], 5),
    shr = round(sm$conf.int[, "exp(coef)"], 4),
    ci_low = round(sm$conf.int[, "2.5%"], 4),
    ci_high = round(sm$conf.int[, "97.5%"], 4),
    z = round(sm$coef[, "z"], 4),
    pvalue = signif(sm$coef[, "p-value"], 4),
    stringsAsFactors = FALSE
  )
  fg_tsv <- file.path(opts$output_dir, "fine_gray_shr.tsv")
  write_tsv(fg_df, fg_tsv)
}

# 3. Plot CIF curves (Primary event solid, Competing event dashed)
t_lbl <- if (!is.null(opts$time_label) && nzchar(opts$time_label)) opts$time_label else infer_time_unit(df$.time)
pal <- phi_palette(length(unique(cif_df$group)), "Prism")
p <- ggplot2::ggplot(cif_df, ggplot2::aes(x = time, y = cif, color = group, linetype = event_type)) +
  ggplot2::geom_step(linewidth = 1.0) +
  ggplot2::scale_color_manual(values = pal) +
  ggplot2::scale_linetype_manual(values = c("Primary" = "solid", "Competing" = "dashed")) +
  ggplot2::scale_y_continuous(limits = c(0, 1)) +
  ggplot2::labs(
    title = "Competing Risks Cumulative Incidence Function (Aalen-Johansen)",
    subtitle = paste0(
      if (!is.null(gray_p_primary)) paste0("Gray's test (Primary) p = ", gray_p_primary, " | ") else "",
      "Naive (1-KM) overestimation bias at t=", round(t_eval, 1), ": +", sprintf("%.1f%%", 100 * max(0, naive_bias))
    ),
    x = paste0("Time (", t_lbl, ")"),
    y = "Cumulative Incidence Probability",
    color = if (has_group) opts$group_col else "Cohort",
    linetype = "Event Type"
  ) +
  theme_phi(base_size = 11)

fig_path <- file.path(opts$output_dir, "competing_risk_cif.png")
save_ggplot(p, fig_path, width = 8.2, height = 5.6)

arts <- list(write_artifact(cif_tsv, "clin_competing_risk", "Aalen-Johansen CIF Table", inputs = opts$clinical))
if (!is.null(fg_tsv)) arts <- c(arts, list(write_artifact(fg_tsv, "clin_competing_risk", "Fine-Gray sHR Regression Table", inputs = opts$clinical)))

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  n_valid = nrow(df),
  n_primary_events = n_primary,
  n_competing_events = n_competing,
  n_censored = n_censored,
  gray_pvalue_primary = gray_p_primary,
  gray_pvalue_competing = gray_p_competing,
  naive_1_minus_km_overestimation_at_q75 = naive_bias,
  cif_tsv = normalizePath(cif_tsv, mustWork = FALSE),
  fine_gray_tsv = if (!is.null(fg_tsv)) normalizePath(fg_tsv, mustWork = FALSE) else NULL,
  figures = list(normalizePath(fig_path, mustWork = FALSE)),
  artifacts = arts,
  warnings = as.list(warnings_out)
))
