#!/usr/bin/env Rscript
# clin_inspect.R — Clinical cohort QC, reverse-KM median follow-up (survival::survfit),
# EPV budget estimation, missingness audit, and optional molecular matrix sample overlap.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("survival")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--time_col", dest = "time_col", type = "character", required = TRUE),
  list(flag = "--event_col", dest = "event_col", type = "character", required = TRUE),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL),
  list(flag = "--matrix", dest = "matrix", type = "character", default = NULL)
), description = "Inspect clinical cohort survival integrity, reverse-KM follow-up, and EPV budget")

df <- read_clinical_table(opts$clinical)
if (!(opts$time_col %in% colnames(df))) fail(paste0("time_col '", opts$time_col, "' not found."))
if (!(opts$event_col %in% colnames(df))) fail(paste0("event_col '", opts$event_col, "' not found."))

scol <- if (!is.null(opts$sample_col) && nzchar(opts$sample_col)) opts$sample_col else colnames(df)[[1L]]
if (!(scol %in% colnames(df))) fail(paste0("sample_col '", scol, "' not found."))

raw_time <- suppressWarnings(as.numeric(df[[opts$time_col]]))
event <- normalize_event(df[[opts$event_col]])

n_total <- nrow(df)
n_nonpos_time <- sum(is.na(raw_time) | raw_time <= 0)
n_missing_event <- sum(is.na(event))
valid <- !is.na(raw_time) & is.finite(raw_time) & raw_time > 0 & !is.na(event)

n_valid <- sum(valid)
if (n_valid < 5L) fail(paste0("Too few valid survival records after QC (n=", n_valid, ")."))

t_v <- raw_time[valid]
e_v <- event[valid]
n_events <- sum(e_v == 1L)
n_censored <- sum(e_v == 0L)
event_rate <- round(n_events / n_valid, 4)
inferred_unit <- infer_time_unit(t_v)

# Reverse-KM median follow-up (Schemper & Smith 1996) using survival::survfit
rev_fit <- survival::survfit(survival::Surv(t_v, 1L - e_v) ~ 1)
rev_tab <- summary(rev_fit)$table
rev_median <- unname(as.numeric(rev_tab["median"]))
rev_lcl <- unname(as.numeric(rev_tab["0.95LCL"]))
rev_ucl <- unname(as.numeric(rev_tab["0.95UCL"]))

# Overall KM median survival
km_fit <- survival::survfit(survival::Surv(t_v, e_v) ~ 1)
km_tab <- summary(km_fit)$table
km_median <- unname(as.numeric(km_tab["median"]))

# EPV budget (Peduzzi et al. >= 10 events per predictor df)
max_df_epv10 <- floor(n_events / 10L)
max_df_epv15 <- floor(n_events / 15L)

# Column missingness summary
col_summary <- lapply(colnames(df), function(cn) {
  v <- df[[cn]]
  n_miss <- sum(is.na(v) | trimws(as.character(v)) == "")
  num_v <- suppressWarnings(as.numeric(v))
  is_num <- sum(!is.na(num_v)) >= 0.85 * max(1L, sum(!is.na(v)))
  list(
    column = cn,
    inferred_type = if (is_num && length(unique(num_v[!is.na(num_v)])) > 5L) "continuous" else "categorical",
    n_missing = n_miss,
    missing_pct = round(100 * n_miss / n_total, 2),
    n_unique = length(unique(v[!is.na(v) & trimws(as.character(v)) != ""]))
  )
})

# Duplicate sample IDs check
sids <- as.character(df[[scol]])
n_dup_ids <- sum(duplicated(sids[!is.na(sids)]))

# Optional molecular matrix overlap
matrix_overlap <- NULL
if (!is.null(opts$matrix) && nzchar(opts$matrix)) {
  mat <- read_clinical_table(opts$matrix)
  mat_samples <- colnames(mat)[-1L]
  ov <- intersect(unique(sids[valid]), mat_samples)
  matrix_overlap <- list(
    matrix = normalizePath(opts$matrix, mustWork = FALSE),
    n_features = nrow(mat),
    n_matrix_samples = length(mat_samples),
    n_overlapping_valid_samples = length(ov),
    overlap_pct_of_valid = round(100 * length(ov) / n_valid, 2)
  )
}

warnings_out <- character(0)
if (n_nonpos_time > 0L) warnings_out <- c(warnings_out, paste0(n_nonpos_time, " records have missing or <= 0 survival time and will be excluded from modeling."))
if (n_dup_ids > 0L) warnings_out <- c(warnings_out, paste0(n_dup_ids, " duplicate sample IDs detected in '", scol, "'."))
if (n_events < 20L) warnings_out <- c(warnings_out, paste0("Low event count (n_events=", n_events, "); multivariable Cox modeling is severely underpowered."))

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  sample_col = scol,
  time_col = opts$time_col,
  event_col = opts$event_col,
  n_total = n_total,
  n_valid_survival = n_valid,
  n_nonpositive_or_missing_time = n_nonpos_time,
  n_missing_event = n_missing_event,
  n_duplicate_sample_ids = n_dup_ids,
  n_events = n_events,
  n_censored = n_censored,
  event_rate = event_rate,
  inferred_time_unit = inferred_unit,
  time_range = c(min(t_v), max(t_v)),
  reverse_km_median_followup = if (is.finite(rev_median)) round(rev_median, 3) else NULL,
  reverse_km_95ci = c(
    if (is.finite(rev_lcl)) round(rev_lcl, 3) else NA_real_,
    if (is.finite(rev_ucl)) round(rev_ucl, 3) else NA_real_
  ),
  overall_km_median_survival = if (is.finite(km_median)) round(km_median, 3) else NULL,
  epv_budget = list(
    max_predictor_df_at_epv10 = max_df_epv10,
    max_predictor_df_at_epv15 = max_df_epv15
  ),
  matrix_overlap = matrix_overlap,
  columns = col_summary,
  warnings = as.list(warnings_out)
))
