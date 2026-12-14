#!/usr/bin/env Rscript
# rna_splicing: Harmonize rMATS (SE/A5SS/A3SS/MXE/RI) and SUPPA2 (.dpsi) differential
# alternative splicing outputs, classify reading-frame impact (frameshift vs in-frame),
# identify multi-hit genes, and plot dPSI volcano + event class summaries.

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
    list(flag = "--splicing_inputs", dest = "splicing_inputs", type = "character", required = TRUE, multiple = TRUE, help = "rMATS (*.MATS.JC.txt) or SUPPA2 (*.dpsi) file(s)."),
    list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE, help = "Output directory."),
    list(flag = "--dpsi_cutoff", dest = "dpsi_cutoff", type = "double", default = 0.10, help = "Minimum |delta-PSI| cutoff."),
    list(flag = "--fdr_cutoff", dest = "fdr_cutoff", type = "double", default = 0.05, help = "Maximum FDR cutoff.")
  ),
  description = "Differential alternative splicing harmonization (rMATS / SUPPA2)."
)

in_files <- unlist(lapply(opts$splicing_inputs, split_csv_arg), use.names = FALSE)
if (length(in_files) == 0L) fail("Provide at least one splicing file via --splicing_inputs.")

infer_event_type <- function(fname, cols) {
  bn <- toupper(basename(fname))
  for (et in c("SE", "A5SS", "A3SS", "MXE", "RI")) {
    if (grepl(paste0("(^|[^A-Z0-9])", et, "([^A-Z0-9]|$)"), bn)) return(et)
  }
  if ("exonStart_0base" %in% cols && "exonEnd" %in% cols) return("SE")
  if ("riExonStart_0base" %in% cols) return("RI")
  if ("1stExonStart_0base" %in% cols) return("MXE")
  "AS"
}

all_events <- list()
warnings_list <- character(0)

for (fp in in_files) {
  df <- read_table_auto(fp)
  cols <- colnames(df)
  if ("IncLevelDifference" %in% cols) {
    # rMATS format
    et <- infer_event_type(fp, cols)
    gene_v <- if ("geneSymbol" %in% cols) gsub("\"", "", as.character(df$geneSymbol)) else as.character(df$GeneID)
    dpsi <- suppressWarnings(as.numeric(df$IncLevelDifference))
    fdr <- suppressWarnings(as.numeric(df$FDR))
    pval <- if ("PValue" %in% cols) suppressWarnings(as.numeric(df$PValue)) else fdr
    exon_len <- if (all(c("exonStart_0base", "exonEnd") %in% cols)) {
      abs(as.numeric(df$exonEnd) - as.numeric(df$exonStart_0base))
    } else if (all(c("riExonStart_0base", "riExonEnd") %in% cols)) {
      abs(as.numeric(df$riExonEnd) - as.numeric(df$riExonStart_0base))
    } else {
      rep(NA_real_, nrow(df))
    }
    ev_id <- paste0(et, "_", if ("ID" %in% cols) df$ID else seq_len(nrow(df)))
    all_events[[length(all_events) + 1L]] <- data.frame(
      event_id = ev_id,
      event_type = et,
      gene = trimws(gene_v),
      dpsi = dpsi,
      p_value = pval,
      fdr = fdr,
      exon_length = exon_len,
      source = basename(fp),
      stringsAsFactors = FALSE
    )
  } else {
    # SUPPA2 dpsi format: col1 = event_id (GENE;TYPE:coords), col2 = dPSI, col3 = p-value
    if (ncol(df) < 3L) fail(sprintf("Unrecognized splicing table format in %s.", fp))
    ev_raw <- as.character(df[[1L]])
    gene_v <- sub(";.*$", "", ev_raw)
    et_v <- sub(":.*$", "", sub("^[^;]+;", "", ev_raw))
    et_v[!nzchar(et_v) | et_v == ev_raw] <- "AS"
    dpsi <- suppressWarnings(as.numeric(df[[2L]]))
    pval <- suppressWarnings(as.numeric(df[[3L]]))
    fdr <- bh_fdr(pval)
    all_events[[length(all_events) + 1L]] <- data.frame(
      event_id = ev_raw,
      event_type = et_v,
      gene = trimws(gene_v),
      dpsi = dpsi,
      p_value = pval,
      fdr = fdr,
      exon_length = NA_real_,
      source = basename(fp),
      stringsAsFactors = FALSE
    )
  }
}

ev_df <- do.call(rbind, all_events)
ev_df <- ev_df[is.finite(ev_df$dpsi) & is.finite(ev_df$fdr), , drop = FALSE]
if (nrow(ev_df) == 0L) fail("No valid splicing events with finite dPSI and FDR found.")
ev_df$significant <- (abs(ev_df$dpsi) >= opts$dpsi_cutoff) & (ev_df$fdr <= opts$fdr_cutoff)
ev_df$frame_impact <- ifelse(
  is.na(ev_df$exon_length) | ev_df$exon_length <= 0, "unknown",
  ifelse((ev_df$exon_length %% 3) == 0, "in_frame_modular", "frameshift_candidate")
)
ev_df <- ev_df[order(ev_df$fdr, -abs(ev_df$dpsi)), , drop = FALSE]
rownames(ev_df) <- NULL

sig_df <- ev_df[ev_df$significant, , drop = FALSE]
gene_hits <- if (nrow(sig_df) > 0L) sort(table(sig_df$gene), decreasing = TRUE) else integer(0)
multi_hit <- gene_hits[gene_hits >= 2L]

# Event class summary
ec_types <- sort(unique(ev_df$event_type))
ec_summary <- lapply(ec_types, function(et) {
  sub <- ev_df[ev_df$event_type == et, , drop = FALSE]
  list(
    event_type = et,
    n_total = as.integer(nrow(sub)),
    n_significant = as.integer(sum(sub$significant)),
    n_inclusion = as.integer(sum(sub$significant & sub$dpsi > 0)),
    n_skipping = as.integer(sum(sub$significant & sub$dpsi < 0))
  )
})

outdir <- opts$output_dir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
tsv_path <- file.path(outdir, "splicing-events.tsv")
write_tsv_utf8(ev_df, tsv_path)

# Volcano plot
fig_path <- file.path(outdir, "splicing-volcano.png")
plot_df <- ev_df
plot_df$neg_log10_fdr <- -log10(pmax(plot_df$fdr, 1e-300))
plot_df$plot_class <- ifelse(plot_df$significant, plot_df$event_type, "ns")
sig_classes <- setdiff(sort(unique(plot_df$plot_class)), "ns")
cls_cols <- c(stats::setNames(phi_palette(max(1L, length(sig_classes)), "Prism")[seq_along(sig_classes)], sig_classes), ns = "grey75")
p_vol <- ggplot2::ggplot(plot_df, ggplot2::aes(x = dpsi, y = neg_log10_fdr, color = plot_class)) +
  ggplot2::geom_point(alpha = 0.75, size = 1.8) +
  ggplot2::scale_color_manual(values = cls_cols) +
  ggplot2::geom_vline(xintercept = c(-opts$dpsi_cutoff, opts$dpsi_cutoff), linetype = "dashed", color = "#475569") +
  ggplot2::geom_hline(yintercept = -log10(opts$fdr_cutoff), linetype = "dashed", color = "#475569") +
  ggplot2::labs(
    title = sprintf("Differential Alternative Splicing (|dPSI|>=%.2f, FDR<=%.2g)", opts$dpsi_cutoff, opts$fdr_cutoff),
    x = "Delta PSI (Case - Control)",
    y = "-log10(FDR)",
    color = "Event Type"
  ) + theme_phi()
save_ggplot(p_vol, fig_path, width = 7.6, height = 5.4)

params_used <- list(dpsi_cutoff = opts$dpsi_cutoff, fdr_cutoff = opts$fdr_cutoff)
artifacts <- list(
  write_artifact(tsv_path, "rna_splicing", "Harmonized differential splicing events", inputs = in_files, parameters = params_used, shape = dim(ev_df)),
  write_artifact(fig_path, "rna_splicing", "Differential splicing delta-PSI volcano plot", inputs = in_files, parameters = params_used)
)

top_multi <- if (length(multi_hit) > 0L) {
  m_names <- utils::head(names(multi_hit), 10L)
  lapply(m_names, function(g) list(gene = g, n_significant_events = as.integer(multi_hit[[g]])))
} else list()

emit(list(
  status = "ok",
  tool = "rna_splicing",
  n_input_files = as.integer(length(in_files)),
  n_events_total = as.integer(nrow(ev_df)),
  n_events_significant = as.integer(nrow(sig_df)),
  n_genes_significant = as.integer(length(gene_hits)),
  n_multi_hit_genes = as.integer(length(multi_hit)),
  n_frameshift_candidates = as.integer(sum(sig_df$frame_impact == "frameshift_candidate")),
  n_in_frame_modular = as.integer(sum(sig_df$frame_impact == "in_frame_modular")),
  event_class_summary = ec_summary,
  top_events = utils::head(sig_df, 15L),
  top_multi_hit_genes = top_multi,
  outputs = list(table = tsv_path, volcano_figure = fig_path),
  artifacts = artifacts,
  warnings = as.list(warnings_list)
))
