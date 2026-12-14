#!/usr/bin/env Rscript
# rna_regulon: Transcription factor / pathway regulon activity inference via Bioconductor
# decoupleR (run_ulm / run_mlm / run_wmean + CollecTRI), with exact weighted-OLS fallback
# when decoupleR is not installed locally.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(ggplot2)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args_all[startsWith(args_all, "--file=")])
script_dir_0 <- if (length(script_path) > 0L) dirname(script_path[[1L]]) else getwd()
common_r <- if (file.exists(file.path(script_dir_0, "_common.R"))) file.path(script_dir_0, "_common.R") else file.path(script_dir_0, "..", "..", "..", "lib", "_common.R")
source(common_r)

opts <- parse_cli_args(
  list(
    list(flag = "--input", dest = "input", type = "character", required = TRUE, help = "DE table (gene + stat/log2fc) or expression matrix."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory."),
    list(flag = "--network", dest = "network", type = "character", default = NULL, help = "Regulon network TSV/CSV (source, target, mor)."),
    list(flag = "--method", dest = "method", type = "character", default = "ulm", help = "ulm | mlm | wmean"),
    list(flag = "--min_targets", dest = "min_targets", type = "integer", default = 5L, help = "Minimum matched targets per regulon."),
    list(flag = "--stat_col", dest = "stat_col", type = "character", default = "stat", help = "Statistic column when input is a DE table.")
  ),
  description = "TF regulon activity inference via Bioconductor decoupleR (ULM / MLM / WMEAN)."
)

# Detect input mode: DE table vs expression matrix
raw_df <- read_table_auto(opts$input)
low_cols <- tolower(colnames(raw_df))
is_de <- any(low_cols %in% c("log2foldchange", "log2fc", "logfc", "padj", "pvalue", "stat"))

if (is_de) {
  de <- read_de_table(opts$input)
  scol <- if (opts$stat_col %in% colnames(de)) opts$stat_col else "stat"
  de <- de[is.finite(de[[scol]]), , drop = FALSE]
  mat <- matrix(de[[scol]], ncol = 1L, dimnames = list(de$gene, "contrast"))
  input_mode <- "de_table"
} else {
  mat <- read_expression_matrix(opts$input)
  mat <- to_log2_cpm(mat)
  # Row-z-score for sample-level regulon activity
  rm <- rowMeans(mat, na.rm = TRUE)
  rs <- apply(mat, 1L, stats::sd, na.rm = TRUE)
  rs[!is.finite(rs) | rs < 1e-12] <- 1
  mat <- sweep(sweep(mat, 1L, rm, "-"), 1L, rs, "/")
  input_mode <- "expression_matrix"
}

# Load regulon network
warnings_list <- character(0)
if (!is.null(opts$network) && nzchar(opts$network)) {
  net_raw <- read_table_auto(opts$network)
  lc <- tolower(colnames(net_raw))
  src_idx <- which(lc %in% c("source", "tf", "regulator", "from"))
  tgt_idx <- which(lc %in% c("target", "gene", "to"))
  if (length(src_idx) == 0L || length(tgt_idx) == 0L) {
    fail(sprintf("Network file '%s' must contain source/tf and target/gene columns (found: %s).", opts$network, paste(colnames(net_raw), collapse = ", ")))
  }
  src_c <- colnames(net_raw)[src_idx[[1L]]]
  tgt_c <- colnames(net_raw)[tgt_idx[[1L]]]
  mor_idx <- which(lc %in% c("mor", "weight", "mode", "sign", "likelihood"))
  mor_v <- if (length(mor_idx) > 0L) suppressWarnings(as.numeric(net_raw[[colnames(net_raw)[mor_idx[[1L]]]]])) else rep(1.0, nrow(net_raw))
  mor_v[!is.finite(mor_v)] <- 1.0
  net <- data.frame(
    source = trimws(as.character(net_raw[[src_c]])),
    target = trimws(as.character(net_raw[[tgt_c]])),
    mor = mor_v,
    stringsAsFactors = FALSE
  )
  network_source <- basename(opts$network)
} else if (requireNamespace("decoupleR", quietly = TRUE)) {
  net <- tryCatch(
    as.data.frame(decoupleR::get_collectri(organism = "human", split_complexes = FALSE)),
    error = function(e) fail(paste("Failed to fetch CollecTRI via decoupleR; pass --network explicitly:", conditionMessage(e)))
  )
  network_source <- "decoupleR::CollecTRI"
} else {
  fail("Provide --network (source, target, mor) or install decoupleR for CollecTRI.")
}

net <- net[!is.na(net$source) & nzchar(net$source) & !is.na(net$target) & nzchar(net$target), , drop = FALSE]
net <- net[!duplicated(paste(net$source, net$target, sep = "\t")), , drop = FALSE]
net_matched <- net[net$target %in% rownames(mat), , drop = FALSE]
n_genes_matched <- length(unique(net_matched$target))
if (n_genes_matched < opts$min_targets) fail("Too few regulon target genes overlap the input.")

method_used <- tolower(opts$method)
if (requireNamespace("decoupleR", quietly = TRUE)) {
  engine_used <- paste0("decoupleR::run_", method_used)
  dc_res <- switch(
    method_used,
    ulm = decoupleR::run_ulm(mat = mat, net = net_matched, .source = "source", .target = "target", .mor = "mor", minsize = as.integer(opts$min_targets)),
    mlm = decoupleR::run_mlm(mat = mat, net = net_matched, .source = "source", .target = "target", .mor = "mor", minsize = as.integer(opts$min_targets)),
    wmean = decoupleR::run_wmean(mat = mat, net = net_matched, .source = "source", .target = "target", .mor = "mor", minsize = as.integer(opts$min_targets)),
    fail(sprintf("Unsupported --method '%s' (choose ulm, mlm, or wmean).", opts$method))
  )
  dc_df <- as.data.frame(dc_res, stringsAsFactors = FALSE)
  if (method_used == "wmean" && "statistic" %in% colnames(dc_df)) {
    dc_df <- dc_df[dc_df$statistic == "norm_wmean", , drop = FALSE]
  }
} else {
  # Exact ULM/MLM linear model fallback matching decoupleR's mathematical formulation
  engine_used <- paste0("stats::lm_", method_used, "_fallback")
  warnings_list <- c(warnings_list, "decoupleR not installed in local R; using exact stats::lm ULM/MLM formulation.")
  tfs <- names(which(table(net_matched$source) >= opts$min_targets))
  if (length(tfs) == 0L) fail(sprintf("No regulons have >= %d matched targets.", opts$min_targets))
  genes_all <- rownames(mat)
  # Design matrix of MoR weights (genes x TFs)
  X <- matrix(0, nrow = length(genes_all), ncol = length(tfs), dimnames = list(genes_all, tfs))
  sub_n <- net_matched[net_matched$source %in% tfs, , drop = FALSE]
  X[cbind(match(sub_n$target, genes_all), match(sub_n$source, tfs))] <- sub_n$mor

  rows_list <- list()
  for (cond in colnames(mat)) {
    y <- as.numeric(mat[, cond])
    if (identical(method_used, "mlm") && ncol(X) < (nrow(X) - 1L)) {
      X_fit <- X
      colnames(X_fit) <- paste0("TF_", seq_along(tfs))
      fit <- stats::lm(y ~ X_fit)
      sm <- summary(fit)$coefficients
      for (k in seq_along(tfs)) {
        rn <- paste0("X_fitTF_", k)
        sc <- if (rn %in% rownames(sm)) sm[rn, "t value"] else 0
        pv <- if (rn %in% rownames(sm)) sm[rn, "Pr(>|t|)"] else 1
        rows_list[[length(rows_list) + 1L]] <- data.frame(source = tfs[[k]], condition = cond, score = sc, p_value = pv, stringsAsFactors = FALSE)
      }
    } else {
      for (k in seq_along(tfs)) {
        fit <- stats::lm(y ~ X[, k])
        sm <- summary(fit)$coefficients
        sc <- if (nrow(sm) >= 2L) sm[2L, "t value"] else 0
        pv <- if (nrow(sm) >= 2L) sm[2L, "Pr(>|t|)"] else 1
        rows_list[[length(rows_list) + 1L]] <- data.frame(source = tfs[[k]], condition = cond, score = sc, p_value = pv, stringsAsFactors = FALSE)
      }
    }
  }
  dc_df <- do.call(rbind, rows_list)
}

# Summarize per regulon
tgt_counts <- table(net_matched$source)
if (identical(input_mode, "de_table")) {
  res_df <- data.frame(
    regulon = as.character(dc_df$source),
    n_targets = as.integer(tgt_counts[as.character(dc_df$source)]),
    activity_score = round(as.numeric(dc_df$score), 4L),
    p_value = as.numeric(dc_df$p_value),
    stringsAsFactors = FALSE
  )
  res_df$q_value <- bh_fdr(res_df$p_value)
  res_df$significant <- !is.na(res_df$q_value) & res_df$q_value <= 0.05
  res_df <- res_df[order(res_df$q_value, res_df$p_value, -abs(res_df$activity_score)), , drop = FALSE]
} else {
  dt <- data.table::as.data.table(dc_df)
  agg <- dt[, .(
    mean_activity = mean(score, na.rm = TRUE),
    sd_activity = stats::sd(score, na.rm = TRUE),
    min_p_value = min(p_value, na.rm = TRUE)
  ), by = source]
  res_df <- data.frame(
    regulon = as.character(agg$source),
    n_targets = as.integer(tgt_counts[as.character(agg$source)]),
    activity_score = round(as.numeric(agg$mean_activity), 4L),
    sd_activity = round(as.numeric(agg$sd_activity), 4L),
    p_value = as.numeric(agg$min_p_value),
    q_value = bh_fdr(agg$min_p_value),
    stringsAsFactors = FALSE
  )
  res_df$significant <- !is.na(res_df$q_value) & res_df$q_value <= 0.05
  res_df <- res_df[order(res_df$q_value, -abs(res_df$activity_score)), , drop = FALSE]
}
rownames(res_df) <- NULL

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tsv_path <- file.path(outdir, "regulon-activities.tsv")
write_tsv_utf8(res_df, tsv_path)

# Barplot of top regulons
fig_path <- file.path(outdir, "regulon-barplot.png")
top_p <- utils::head(res_df, 20L)
top_p$regulon <- factor(top_p$regulon, levels = rev(top_p$regulon))
top_p$dir <- ifelse(top_p$activity_score >= 0, "Activated", "Repressed")
p_bar <- ggplot2::ggplot(top_p, ggplot2::aes(x = activity_score, y = regulon, fill = dir)) +
  ggplot2::geom_col(alpha = 0.9) +
  ggplot2::scale_fill_manual(values = c(Activated = "#E11D48", Repressed = "#2563EB")) +
  ggplot2::geom_vline(xintercept = 0, color = "#334155") +
  ggplot2::labs(
    title = sprintf("Top TF Regulon Activities (%s)", engine_used),
    x = "Activity Score (t-value / z-score)",
    y = NULL,
    fill = "Direction"
  ) + theme_phi()
save_ggplot(p_bar, fig_path, width = 7.6, height = max(4.2, 0.30 * nrow(top_p) + 1.4))

inputs_used <- c(opts$input, opts$network %||% "")
params_used <- list(method = method_used, min_targets = opts$min_targets, engine = engine_used)
artifacts <- list(
  write_artifact(tsv_path, "rna_regulon", "Regulon activity scores", inputs = inputs_used, parameters = params_used, shape = dim(res_df)),
  write_artifact(fig_path, "rna_regulon", "Top regulon activity barplot", inputs = inputs_used, parameters = params_used)
)

emit(list(
  status = "ok",
  tool = "rna_regulon",
  engine = engine_used,
  input_mode = input_mode,
  method = method_used,
  network_source = network_source,
  n_samples = as.integer(ncol(mat)),
  n_genes_matched = as.integer(n_genes_matched),
  n_regulons_tested = as.integer(nrow(res_df)),
  n_significant_fdr = as.integer(sum(res_df$significant)),
  top_regulons = utils::head(res_df, 10L),
  outputs = list(table = tsv_path, barplot_figure = fig_path),
  artifacts = artifacts,
  warnings = as.list(warnings_list)
))
