#!/usr/bin/env Rscript
# mg_mag_qc.R — Assembly QUAST summary + CheckM2/CheckM MIMAG quality tiering (HQ/MQ/LQ)
# + optional bin FASTA filtering into a clean directory with manifest.

suppressPackageStartupMessages({
  library(ggplot2)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--checkm", dest = "checkm", type = "character", default = NULL,
       help = "CheckM2 quality_report.tsv or CheckM qa TSV"),
  list(flag = "--quast", dest = "quast", type = "character", default = NULL,
       help = "Optional QUAST report.tsv for assembly N50/L50/GC audit"),
  list(flag = "--bins_dir", dest = "bins_dir", type = "character", default = NULL,
       help = "Optional directory of bin FASTAs to filter into output_dir/passing_bins"),
  list(flag = "--min_completeness", dest = "min_completeness", type = "double", default = 50.0,
       help = "Minimum completeness (%) to pass bin filter (default 50 = MIMAG MQ floor)"),
  list(flag = "--max_contamination", dest = "max_contamination", type = "double", default = 10.0,
       help = "Maximum contamination (%) to pass bin filter (default 10 = MIMAG MQ ceiling)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/mag_qc",
       help = "Output directory")
), description = "CheckM2/CheckM MIMAG quality tiering, optional QUAST summary, and bin FASTA filtering.")

if (is.null(opts$checkm) && is.null(opts$quast)) fail("Provide at least --checkm or --quast.")
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

artifacts <- list()
quast_summary <- NULL
mimag_summary <- NULL

# 1. Optional QUAST report parsing
if (!is.null(opts$quast) && file.exists(opts$quast)) {
  qdf <- read_table_auto(opts$quast)
  q_out <- file.path(opts$output_dir, "quast_summary.tsv")
  data.table::fwrite(qdf, q_out, sep = "\t")
  artifacts$quast_tsv <- write_artifact(q_out, tool = "mg_mag_qc.R", title = "QUAST Assembly Summary", inputs = opts$quast)
  quast_summary <- list(n_metrics = nrow(qdf), n_assemblies = ncol(qdf) - 1L)
}

# 2. CheckM2 / CheckM MIMAG tiering
if (!is.null(opts$checkm)) {
  df <- read_table_auto(opts$checkm)
  lc <- tolower(colnames(df))
  id_col <- colnames(df)[[which(lc %in% c("name", "bin id", "bin_id", "genome", "mag"))[[1L]]]]
  comp_col <- colnames(df)[[which(grepl("completeness", lc))[[1L]]]]
  cont_col <- colnames(df)[[which(grepl("contamination", lc))[[1L]]]]

  qc <- data.frame(
    bin_id = as.character(df[[id_col]]),
    completeness = suppressWarnings(as.numeric(df[[comp_col]])),
    contamination = suppressWarnings(as.numeric(df[[cont_col]])),
    stringsAsFactors = FALSE
  )
  qc$quality_score <- round(qc$completeness - 5 * qc$contamination, 2)
  qc$mimag_tier <- ifelse(qc$completeness > 90 & qc$contamination < 5, "HQ_candidate",
                   ifelse(qc$completeness >= 50 & qc$contamination < 10, "MQ", "LQ"))
  qc$pass_filter <- qc$completeness >= opts$min_completeness & qc$contamination <= opts$max_contamination

  qc_tsv <- file.path(opts$output_dir, "mag_mimag_qc.tsv")
  data.table::fwrite(qc, qc_tsv, sep = "\t")
  artifacts$mimag_qc_tsv <- write_artifact(qc_tsv, tool = "mg_mag_qc.R", title = "MAG MIMAG Quality Tiers", inputs = opts$checkm)

  # Scatter plot
  p <- ggplot(qc, aes(x = completeness, y = contamination, color = mimag_tier)) +
    geom_point(size = 2.6, alpha = 0.85) +
    geom_vline(xintercept = c(50, 90), linetype = "dashed", color = "#4A5568", linewidth = 0.4) +
    geom_hline(yintercept = c(5, 10), linetype = "dashed", color = "#4A5568", linewidth = 0.4) +
    scale_color_manual(values = c(HQ_candidate = "#1E8449", MQ = "#1B4F72", LQ = "#CBD5E0")) +
    labs(
      title = "MAG Quality Assessment (MIMAG Tiers)",
      subtitle = sprintf("Total: %d | HQ_candidate (>90/<5): %d | MQ (>=50/<10): %d | LQ: %d",
                         nrow(qc), sum(qc$mimag_tier == "HQ_candidate"), sum(qc$mimag_tier == "MQ"), sum(qc$mimag_tier == "LQ")),
      x = "Completeness (%)", y = "Contamination (%)", color = "MIMAG Tier"
    ) +
    theme_phi()
  png_path <- file.path(opts$output_dir, "mag_mimag_scatter.png")
  save_png(p, png_path, width = 8, height = 5.5)
  artifacts$mimag_scatter_png <- write_artifact(png_path, tool = "mg_mag_qc.R", title = "MAG MIMAG Scatter Plot", inputs = opts$checkm)

  # Optional bin FASTA filtering
  n_copied <- 0L
  if (!is.null(opts$bins_dir) && dir.exists(opts$bins_dir)) {
    pass_dir <- file.path(opts$output_dir, "passing_bins")
    dir.create(pass_dir, recursive = TRUE, showWarnings = FALSE)
    all_fa <- list.files(opts$bins_dir, pattern = "\\.(fa|fna|fasta)(\\.gz)?$", full.names = TRUE)
    pass_ids <- qc$bin_id[qc$pass_filter]
    man_rows <- list()
    for (fa in all_fa) {
      stem <- sub("\\.(fa|fna|fasta)(\\.gz)?$", "", basename(fa), ignore.case = TRUE)
      if (stem %in% pass_ids || basename(fa) %in% pass_ids) {
        dest <- file.path(pass_dir, basename(fa))
        file.copy(fa, dest, overwrite = TRUE)
        n_copied <- n_copied + 1L
        man_rows[[length(man_rows) + 1L]] <- data.frame(bin_id = stem, source = fa, copied_path = dest, stringsAsFactors = FALSE)
      }
    }
    if (length(man_rows) > 0L) {
      man_tsv <- file.path(opts$output_dir, "passing_bins_manifest.tsv")
      data.table::fwrite(do.call(rbind, man_rows), man_tsv, sep = "\t")
      artifacts$passing_manifest_tsv <- write_artifact(man_tsv, tool = "mg_mag_qc.R", title = "Passing MAG Bins Manifest", inputs = opts$checkm)
    }
  }

  mimag_summary <- list(
    n_bins = nrow(qc),
    n_hq_candidate = as.integer(sum(qc$mimag_tier == "HQ_candidate")),
    n_mq = as.integer(sum(qc$mimag_tier == "MQ")),
    n_lq = as.integer(sum(qc$mimag_tier == "LQ")),
    n_passing_filter = as.integer(sum(qc$pass_filter)),
    n_fastas_copied = n_copied,
    hq_caveat = "Strict MIMAG HQ also requires 5S/16S/23S rRNA and >=18 tRNAs; verify via mg_mag_function.R."
  )
}

emit(list(
  tool = "mg_mag_qc.R",
  quast = quast_summary,
  mimag = mimag_summary,
  artifacts = artifacts
))
