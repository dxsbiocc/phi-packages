#!/usr/bin/env Rscript
# clin_table1.R — Publication-ready Baseline Characteristics Table (Table 1)
# powered by tableone::CreateTableOne with Shapiro-Wilk normality assessment,
# parametric & non-parametric p-values, exact tests, and Standardized Mean Differences (SMD).

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("tableone")
require_pkg("ggplot2")

opts <- parse_cli(list(
  list(flag = "--clinical", dest = "clinical", type = "character", required = TRUE),
  list(flag = "--variables", dest = "variables", type = "character", multi = TRUE, required = TRUE),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL),
  list(flag = "--categorical_cols", dest = "categorical_cols", type = "character", multi = TRUE, default = NULL),
  list(flag = "--continuous_cols", dest = "continuous_cols", type = "character", multi = TRUE, default = NULL),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE)
), description = "Build publication-ready Baseline Characteristics Table 1 with tableone + SMD")

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)
df <- read_clinical_table(opts$clinical)

vars <- intersect(opts$variables, colnames(df))
missing_vars <- setdiff(opts$variables, colnames(df))
if (length(missing_vars) > 0L) fail(paste0("Variables not found in clinical table: ", paste(missing_vars, collapse = ", ")))

has_group <- !is.null(opts$group_col) && nzchar(opts$group_col)
if (has_group) {
  if (!(opts$group_col %in% colnames(df))) fail(paste0("group_col '", opts$group_col, "' not found."))
  df <- df[!is.na(df[[opts$group_col]]) & nzchar(trimws(as.character(df[[opts$group_col]]))), , drop = FALSE]
  df[[opts$group_col]] <- as.factor(trimws(as.character(df[[opts$group_col]])))
  vars <- setdiff(vars, opts$group_col)
}
if (length(vars) == 0L) fail("No summary variables remaining after excluding group_col.")

# Classify continuous vs categorical & check Shapiro-Wilk normality for continuous variables
cat_vars <- character(0)
cont_vars <- character(0)
nonnormal_vars <- character(0)
exact_vars <- character(0)

for (v in vars) {
  if (v %in% opts$categorical_cols) {
    df[[v]] <- as.factor(trimws(as.character(df[[v]])))
    cat_vars <- c(cat_vars, v)
  } else if (v %in% opts$continuous_cols) {
    df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
    cont_vars <- c(cont_vars, v)
  } else {
    num_v <- suppressWarnings(as.numeric(df[[v]]))
    n_non_na <- sum(!is.na(df[[v]]) & nzchar(trimws(as.character(df[[v]]))))
    if (sum(!is.na(num_v)) >= 0.85 * max(1L, n_non_na) && length(unique(num_v[!is.na(num_v)])) > 5L) {
      df[[v]] <- num_v
      cont_vars <- c(cont_vars, v)
    } else {
      df[[v]] <- as.factor(trimws(as.character(df[[v]])))
      cat_vars <- c(cat_vars, v)
    }
  }
}

set.seed(42L)
for (cv in cont_vars) {
  x <- df[[cv]][is.finite(df[[cv]])]
  if (length(x) >= 3L) {
    x_sub <- if (length(x) > 5000L) sample(x, 5000L) else x
    sw_p <- tryCatch(stats::shapiro.test(x_sub)$p.value, error = function(e) 1.0)
    if (is.finite(sw_p) && sw_p < 0.05) nonnormal_vars <- c(nonnormal_vars, cv)
  }
}

if (has_group) {
  for (fv in cat_vars) {
    tab <- table(df[[fv]], df[[opts$group_col]])
    if (nrow(tab) >= 2L && ncol(tab) >= 2L) {
      exp_min <- suppressWarnings(min(stats::chisq.test(tab)$expected))
      if (is.finite(exp_min) && exp_min < 5) exact_vars <- c(exact_vars, fv)
    }
  }
}

t1 <- if (has_group) {
  tableone::CreateTableOne(vars = vars, strata = opts$group_col, data = df, factorVars = cat_vars, addOverall = TRUE)
} else {
  tableone::CreateTableOne(vars = vars, data = df, factorVars = cat_vars)
}

mat <- print(
  t1,
  nonnormal = nonnormal_vars,
  exact = exact_vars,
  smd = has_group,
  showAllLevels = TRUE,
  missing = TRUE,
  quote = FALSE,
  noSpaces = TRUE,
  printToggle = FALSE
)

out_df <- data.frame(Variable = rownames(mat), as.data.frame(mat, stringsAsFactors = FALSE), check.names = FALSE, row.names = NULL)
out_tsv <- file.path(opts$output_dir, "table1.tsv")
write_tsv(out_df, out_tsv)

figures <- character(0)
# Plot SMD Love plot if stratified
if (has_group && "SMD" %in% colnames(out_df)) {
  smd_vals <- suppressWarnings(as.numeric(out_df$SMD))
  smd_df <- data.frame(
    Variable = trimws(out_df$Variable),
    SMD = smd_vals,
    stringsAsFactors = FALSE
  )
  smd_df <- smd_df[is.finite(smd_df$SMD) & nzchar(smd_df$Variable), , drop = FALSE]
  if (nrow(smd_df) > 0L) {
    smd_df$Imbalanced <- ifelse(smd_df$SMD >= 0.10, "Imbalanced (>= 0.10)", "Balanced (< 0.10)")
    smd_df$Variable <- factor(smd_df$Variable, levels = rev(smd_df$Variable))
    p <- ggplot2::ggplot(smd_df, ggplot2::aes(x = SMD, y = Variable, color = Imbalanced)) +
      ggplot2::geom_vline(xintercept = 0.10, linetype = "dashed", color = "#cc503e", linewidth = 0.8) +
      ggplot2::geom_segment(ggplot2::aes(x = 0, xend = SMD, y = Variable, yend = Variable), linewidth = 0.8, alpha = 0.6) +
      ggplot2::geom_point(size = 3.2) +
      ggplot2::scale_color_manual(values = c("Balanced (< 0.10)" = "#1d6996", "Imbalanced (>= 0.10)" = "#cc503e")) +
      ggplot2::labs(
        title = paste0("Baseline Covariate Balance (SMD across ", opts$group_col, ")"),
        subtitle = "Dashed line: |SMD| = 0.10 balance threshold",
        x = "Standardized Mean Difference (SMD)", y = NULL, color = NULL
      ) +
      theme_phi(base_size = 11) +
      ggplot2::theme(legend.position = "bottom")
    fig_path <- file.path(opts$output_dir, "table1_smd.png")
    save_ggplot(p, fig_path, width = 7.5, height = max(4.2, 0.38 * nrow(smd_df) + 1.8))
    figures <- c(figures, fig_path)
  }
}

art <- write_artifact(
  path = out_tsv,
  tool = "clin_table1",
  title = "Baseline Characteristics Table 1",
  inputs = opts$clinical,
  parameters = list(group_col = opts$group_col, variables = vars, nonnormal_vars = nonnormal_vars, exact_vars = exact_vars),
  shape = list(rows = nrow(out_df), cols = ncol(out_df))
)

emit(list(
  clinical = normalizePath(opts$clinical, mustWork = FALSE),
  group_col = opts$group_col,
  n_total = nrow(df),
  continuous_vars = as.list(cont_vars),
  categorical_vars = as.list(cat_vars),
  nonnormal_vars_shapiro = as.list(nonnormal_vars),
  exact_test_vars = as.list(exact_vars),
  table1_tsv = normalizePath(out_tsv, mustWork = FALSE),
  figures = as.list(normalizePath(figures, mustWork = FALSE)),
  artifacts = list(art)
))
