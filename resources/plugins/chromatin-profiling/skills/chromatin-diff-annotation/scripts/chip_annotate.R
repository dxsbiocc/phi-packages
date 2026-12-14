#!/usr/bin/env Rscript
# Annotate peaks against a user-supplied TxDb or GTF/GFF3 with ChIPseeker
# (genomic feature distribution, nearest gene, distance to TSS) and draw TSS
# coverage profiles + peak heatmaps. Accepts a peak file/dir, a sample sheet,
# or a saved .rds object (DBA, GRanges, or GRangesList).

.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(f) == 0L) return(getwd())
  normalizePath(dirname(f[[1L]]), winslash = "/", mustWork = FALSE)
}
.sd <- .get_script_dir()
.common_candidates <- c(
  file.path(.sd, "..", "..", "..", "lib", "_common.R"),
  file.path(.sd, "_common.R")
)
.common_path <- .common_candidates[file.exists(.common_candidates)][1L]
if (is.na(.common_path)) stop("Cannot locate _common.R", call. = FALSE)
source(.common_path, local = FALSE)

flags <- parse_flags()
data_path <- flag_req(flags, "input")
output_object <- flag_str(flags, "output")
figures_dir <- flag_str(flags, "figures_dir")
peak_paths <- flag_vec(flags, "peaks")
sample_sheet_path <- resolve_sample_sheet_path(data_path, flag_str(flags, "sample_sheet"))
gtf_path <- flag_str(flags, "gtf")
txdb_path <- flag_str(flags, "txdb")
org_db <- flag_str(flags, "org_db")
tss_upstream <- flag_int(flags, "tss_upstream", 3000L)
tss_downstream <- flag_int(flags, "tss_downstream", 3000L)
blacklist_path <- flag_str(flags, "blacklist")
genome <- flag_str(flags, "genome")
seed <- flag_int(flags, "seed", 42L)

init_chip_runtime(seed)
need("ChIPseeker", "txdbmaker", "GenomicRanges", "rtracklayer")

analysis_steps <- c("setup")
figure_paths <- list()
sample_sheet <- NULL
dba_object <- NULL
consensus_peaks <- NULL
peak_list <- NULL

sink(stderr())
if (grepl("\\.rds$", data_path, ignore.case = TRUE)) {
  obj <- read_object(data_path)
  if (inherits(obj, "DBA")) {
    dba_object <- obj
    consensus_peaks <- DiffBind::dba.peakset(obj, bRetrieve = TRUE)
  } else if (inherits(obj, "GRanges")) {
    consensus_peaks <- obj
  } else if (inherits(obj, "GRangesList")) {
    peak_list <- obj
  } else if (is.data.frame(obj)) {
    consensus_peaks <- df_to_granges(obj, "saved data.frame")
  } else if (is.list(obj) && !is.null(obj$full_table) && is.data.frame(obj$full_table)) {
    consensus_peaks <- df_to_granges(obj$full_table, "saved result table")
  } else {
    fail("saved object is not a DBA, GRanges, GRangesList, or region data.frame; cannot annotate")
  }
} else if (is.null(sample_sheet_path) && grepl("\\.(tsv|csv)$", data_path, ignore.case = TRUE) && file.exists(data_path)) {
  sep_ch <- if (grepl("\\.csv$", data_path, ignore.case = TRUE)) "," else "\t"
  df_in <- utils::read.delim(data_path, sep = sep_ch, stringsAsFactors = FALSE, check.names = FALSE, comment.char = "")
  consensus_peaks <- df_to_granges(df_in, basename(data_path))
  analysis_steps <- c(analysis_steps, "load-regions-table")
} else {
  if (!is.null(sample_sheet_path) && nzchar(sample_sheet_path)) {
    ss <- load_sample_sheet(data_path, sample_sheet_path, build_dba = have("DiffBind"))
    sample_sheet <- ss$sample_sheet
    dba_object <- ss$dba_object
    sample_sheet_path <- ss$sample_sheet_path
    analysis_steps <- c(analysis_steps, "load-sample-sheet")
  }
  peak_list <- load_peaks(data_path, peak_paths, sample_sheet, sample_sheet_path)
  analysis_steps <- c(analysis_steps, "load-peaks")
}

if ((!is.null(blacklist_path) && nzchar(blacklist_path)) || (!is.null(genome) && nzchar(genome))) {
  bl <- filter_blacklist(peak_list = peak_list, consensus_peaks = consensus_peaks,
                         blacklist_path = blacklist_path, genome = genome)
  peak_list <- bl$peak_list
  consensus_peaks <- bl$consensus_peaks
  analysis_steps <- c(analysis_steps, "blacklist-filter")
}

# Lean annotation strategy: load user TxDb or build from user GTF/GFF3
if (!is.null(txdb_path) && nzchar(txdb_path)) {
  if (!file.exists(txdb_path)) fail("TxDb file not found: ", txdb_path)
  txdb <- AnnotationDbi::loadDb(txdb_path)
  info("loaded user TxDb: ", txdb_path)
} else if (!is.null(gtf_path) && nzchar(gtf_path)) {
  if (!file.exists(gtf_path)) fail("annotation file not found: ", gtf_path)
  info("building TxDb from ", gtf_path)
  txdb <- txdbmaker::makeTxDbFromGFF(gtf_path)
} else {
  fail("annotation needs a user GTF/GFF3 (--gtf) or TxDb .sqlite (--txdb). The plugin bundles no target-genome TxDb (lean annotation strategy).")
}

txdb_seqlevels <- GenomeInfoDb::seqlevels(txdb)
peaks <- if (!is.null(consensus_peaks)) {
  if (length(consensus_peaks) == 0L) fail("no peaks remain after filtering; cannot annotate")
  harmonize_seqlevels(consensus_peaks, txdb_seqlevels)
} else if (!is.null(peak_list)) {
  non_empty <- Filter(function(p) length(p) > 0L, as.list(peak_list))
  if (length(non_empty) == 0L) fail("no peaks remain after filtering; cannot annotate")
  lapply(non_empty, function(p) harmonize_seqlevels(p, txdb_seqlevels))
} else {
  fail("no peaks available to annotate")
}

anno_args <- list(
  TxDb = txdb,
  tssRegion = c(-tss_upstream, tss_downstream),
  level = "gene",
  verbose = FALSE
)
if (!is.null(org_db) && nzchar(org_db)) {
  if (have(org_db)) {
    anno_args$annoDb <- org_db
  } else {
    info("note: ", org_db, " is not installed; gene symbols unavailable, reporting gene ids")
  }
}

annotation_result <- if (inherits(peaks, "GRanges")) {
  do.call(ChIPseeker::annotatePeak, c(list(peak = peaks), anno_args))
} else {
  lapply(peaks, function(p) do.call(ChIPseeker::annotatePeak, c(list(peak = p), anno_args)))
}

if (!is.null(figures_dir) && nzchar(figures_dir)) {
  p_bar <- tryCatch(
    show_plot(ChIPseeker::plotAnnoBar(annotation_result), "feature-distribution", figures_dir = figures_dir),
    error = function(e) { info("warning: feature-distribution plot failed: ", conditionMessage(e)); NULL }
  )
  if (!is.null(p_bar)) figure_paths[["feature-distribution"]] <- p_bar
  p_tss <- tryCatch(
    show_plot(ChIPseeker::plotDistToTSS(annotation_result), "tss-distance", figures_dir = figures_dir),
    error = function(e) { info("warning: tss-distance plot failed: ", conditionMessage(e)); NULL }
  )
  if (!is.null(p_tss)) figure_paths[["tss-distance"]] <- p_tss
}

anno_df <- if (inherits(annotation_result, "csAnno")) {
  as.data.frame(annotation_result)
} else {
  dfs <- Filter(Negate(is.null), lapply(names(annotation_result), function(nm) {
    df <- as.data.frame(annotation_result[[nm]])
    if (nrow(df) == 0L) return(NULL)
    df$sample <- nm
    df
  }))
  if (length(dfs) > 0L) do.call(rbind, dfs) else data.frame()
}
analysis_steps <- c(analysis_steps, "annotate")

# TSS coverage profile & peak heatmap
if (!is.null(figures_dir) && nzchar(figures_dir)) {
  p_prof <- tryCatch({
    profile <- ChIPseeker::plotAvgProf2(
      peaks, TxDb = txdb,
      upstream = tss_upstream, downstream = tss_downstream,
      conf = 0.95, res = 500,
      xlab = "Distance to TSS (bp)", ylab = "Read count frequency"
    )
    show_plot(profile, "tss-profile", figures_dir = figures_dir)
  }, error = function(e) {
    info("warning: tss-profile plot skipped: ", conditionMessage(e))
    NULL
  })
  if (!is.null(p_prof)) figure_paths[["tss-profile"]] <- p_prof

  p_hm <- tryCatch(
    show_plot_fn(
      function() ChIPseeker::peakHeatmap(
        peaks, TxDb = txdb,
        upstream = tss_upstream, downstream = tss_downstream
      ),
      "peak-heatmap", figures_dir = figures_dir
    ),
    error = function(e) {
      info("warning: peak-heatmap plot skipped: ", conditionMessage(e))
      NULL
    }
  )
  if (!is.null(p_hm)) figure_paths[["peak-heatmap"]] <- p_hm
  analysis_steps <- c(analysis_steps, "coverage-profile")
}

tool_output <- NULL
written_tables <- character(0)
if (!is.null(output_object) && nzchar(output_object)) {
  written_tables <- save_chip_outputs(
    output_object = output_object,
    dba_object = dba_object,
    consensus_peaks = consensus_peaks,
    anno_df = anno_df,
    annotation_result = annotation_result
  )
  tool_output <- output_object
  analysis_steps <- c(analysis_steps, "save")
}
sink()

feature_distribution <- if (!is.null(anno_df) && "annotation" %in% colnames(anno_df)) {
  counts <- table(anno_df$annotation)
  lapply(names(counts), function(feature) {
    list(feature = feature, n_peaks = as.integer(counts[[feature]]))
  })
} else NULL

ann_source <- if (!is.null(txdb_path) && nzchar(txdb_path)) txdb_path else gtf_path

emit(list(
  input = data_path,
  output = tool_output,
  n_peaks = if (!is.null(anno_df)) nrow(anno_df) else 0L,
  annotation_source = ann_source,
  tss_region = c(-tss_upstream, tss_downstream),
  feature_distribution = feature_distribution,
  gene_symbols = !is.null(org_db) && nzchar(org_db) && have(org_db),
  tables = chr(written_tables),
  figures = chr(unlist(figure_paths, use.names = FALSE)),
  steps = chr(analysis_steps)
))
