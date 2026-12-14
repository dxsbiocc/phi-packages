#!/usr/bin/env Rscript
# clin_deidentify.R — Offline zero-network PHI scanner & deterministic de-identification
# for Chinese and English clinical tables (drops direct identifiers, salted SHA-256 MRN
# pseudonymization, consistent per-patient date shifts preserving exact survival intervals).

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--output", dest = "output", type = "character", default = NULL),
  list(flag = "--check_only", dest = "check_only", type = "logical", default = FALSE),
  list(flag = "--subject_col", dest = "subject_col", type = "character", default = NULL),
  list(flag = "--salt", dest = "salt", type = "character", default = "phi_clinical_salt_v1"),
  list(flag = "--max_shift_days", dest = "max_shift_days", type = "integer", default = 90L)
), description = "Offline PHI scanner and deterministic de-identification for clinical tables")

if (!opts$check_only && (is.null(opts$output) || !nzchar(opts$output))) {
  fail("--output is required unless --check_only is true.")
}

df <- read_clinical_table(opts$clinical)
cols <- colnames(df)
low_cols <- tolower(trimws(cols))

# Direct PHI column patterns (English + Chinese)
direct_phi_rx <- paste0(
  "(",
  "patient_?name|full_?name|^name$|first_?name|last_?name|",
  "id_?card|national_?id|ssn|social_?security|",
  "phone|mobile|tel$|telephone|email|e_?mail|address|home_?addr|wechat|qq|",
  "姓名|身份证|手机号|电话|邮箱|住址|家庭地址|联系人",
  ")"
)
mrn_rx <- "(^mrn$|medical_?record|hospital_?id|inpatient_?id|outpatient_?id|病案号|住院号|门诊号|就诊卡号)"
date_col_rx <- "(date|_dt$|_time$|dob|birth|admit|discharge|diag|death|follow|surgery|日期|出生|入院|出院|诊断时间|随访)"

# Value-level regex scanners
cn_id_rx <- "\\b[1-9]\\d{5}(19|20)\\d{2}(0[1-9]|1[0-2])(0[1-9]|[12]\\d|3[01])\\d{3}[0-9Xx]\\b"
phone_rx <- "(?<!\\d)1[3-9]\\d{9}(?!\\d)"
email_rx <- "[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\\.[A-Za-z]{2,}"
iso_date_rx <- "^\\d{4}[-/]\\d{1,2}[-/]\\d{1,2}"

direct_drop_cols <- character(0)
mrn_cols <- character(0)
date_cols <- character(0)
value_hits <- list()

for (i in seq_along(cols)) {
  cn <- cols[[i]]
  lc <- low_cols[[i]]
  vals <- as.character(df[[cn]])
  vals_nz <- vals[!is.na(vals) & nzchar(trimws(vals))]
  sample_vals <- head(vals_nz, 500L)

  is_direct_name <- grepl(direct_phi_rx, lc, perl = TRUE)
  has_cn_id <- any(grepl(cn_id_rx, sample_vals, perl = TRUE))
  has_phone <- any(grepl(phone_rx, sample_vals, perl = TRUE))
  has_email <- any(grepl(email_rx, sample_vals, perl = TRUE))

  if (is_direct_name || has_cn_id || has_phone || has_email) {
    direct_drop_cols <- c(direct_drop_cols, cn)
    reasons <- c(
      if (is_direct_name) "column_name",
      if (has_cn_id) "national_id_pattern",
      if (has_phone) "phone_pattern",
      if (has_email) "email_pattern"
    )
    value_hits[[cn]] <- reasons
  } else if (grepl(mrn_rx, lc, perl = TRUE)) {
    mrn_cols <- c(mrn_cols, cn)
  } else if (grepl(date_col_rx, lc, perl = TRUE) && length(sample_vals) > 0L &&
             mean(grepl(iso_date_rx, sample_vals, perl = TRUE)) >= 0.5) {
    date_cols <- c(date_cols, cn)
  }
}

phi_detected <- (length(direct_drop_cols) + length(mrn_cols) + length(date_cols)) > 0L

if (opts$check_only) {
  emit(list(
    clinical = normalizePath(opts$clinical, mustWork = FALSE),
    mode = "check_only",
    n_rows = nrow(df),
    n_cols = ncol(df),
    phi_detected = phi_detected,
    direct_identifier_columns = direct_drop_cols,
    mrn_columns = mrn_cols,
    date_columns = date_cols,
    detection_reasons = value_hits,
    safe_to_model = !phi_detected
  ))
}

# Deterministic salted hashing via openssl::sha256
hash_token <- function(vec, salt) {
  if (requireNamespace("openssl", quietly = TRUE)) {
    vapply(as.character(vec), function(v) {
      if (is.na(v) || !nzchar(trimws(v))) return(NA_character_)
      paste0("SUBJ_", substr(as.character(openssl::sha256(paste0(salt, "::", trimws(v)))), 1L, 12L))
    }, character(1L), USE.NAMES = FALSE)
  } else {
    vapply(as.character(vec), function(v) {
      if (is.na(v) || !nzchar(trimws(v))) return(NA_character_)
      raw_sum <- sum(as.integer(charToRaw(paste0(salt, "::", trimws(v)))) * seq_len(nchar(paste0(salt, "::", trimws(v)))))
      sprintf("SUBJ_%012X", raw_sum %% 281474976710655)
    }, character(1L), USE.NAMES = FALSE)
  }
}

# Compute consistent per-subject integer day shift in [-max_shift, +max_shift]
subj_key <- if (!is.null(opts$subject_col) && opts$subject_col %in% cols) {
  as.character(df[[opts$subject_col]])
} else if (length(mrn_cols) > 0L) {
  as.character(df[[mrn_cols[[1L]]]])
} else {
  as.character(seq_len(nrow(df)))
}

max_shift <- max(1L, abs(as.integer(opts$max_shift_days)))
compute_shift <- function(keys, salt, max_d) {
  vapply(keys, function(k) {
    h <- if (requireNamespace("openssl", quietly = TRUE)) {
      as.character(openssl::sha256(paste0(salt, "::shift::", k)))
    } else {
      sprintf("%08x", sum(as.integer(charToRaw(paste0(salt, k)))) %% 1000000L)
    }
    int_val <- strtoi(substr(h, 1L, 7L), base = 16L)
    as.integer((int_val %% (2L * max_d + 1L)) - max_d)
  }, integer(1L), USE.NAMES = FALSE)
}
day_shifts <- compute_shift(subj_key, opts$salt, max_shift)

out_df <- df
if (length(direct_drop_cols) > 0L) {
  out_df <- out_df[, setdiff(colnames(out_df), direct_drop_cols), drop = FALSE]
}
for (mc in mrn_cols) {
  if (mc %in% colnames(out_df)) out_df[[mc]] <- hash_token(out_df[[mc]], opts$salt)
}
for (dc in date_cols) {
  if (dc %in% colnames(out_df)) {
    parsed <- suppressWarnings(as.Date(as.character(out_df[[dc]])))
    shifted <- parsed + day_shifts
    out_df[[dc]] <- ifelse(is.na(shifted), NA_character_, format(shifted, "%Y-%m-%d"))
  }
}

dir.create(dirname(opts$output), recursive = TRUE, showWarnings = FALSE)
sep_out <- if (grepl("\\.csv$", opts$output, ignore.case = TRUE)) "," else "\t"
data.table::fwrite(out_df, file = opts$output, sep = sep_out, na = "NA")

art <- write_artifact(
  path = opts$output,
  tool = "clin_deidentify",
  title = "De-identified Clinical Cohort Table",
  inputs = opts$clinical,
  parameters = list(max_shift_days = max_shift, dropped_cols = direct_drop_cols, pseudonymized_cols = mrn_cols, shifted_date_cols = date_cols),
  shape = list(rows = nrow(out_df), cols = ncol(out_df))
)

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  output = normalizePath(opts$output, mustWork = FALSE),
  n_rows = nrow(out_df),
  n_cols = ncol(out_df),
  phi_detected = phi_detected,
  dropped_columns = direct_drop_cols,
  pseudonymized_columns = mrn_cols,
  shifted_date_columns = date_cols,
  max_shift_days = max_shift,
  artifacts = list(art)
))
