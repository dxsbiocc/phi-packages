#!/usr/bin/env Rscript
# Raw LC-MS mzML/mzXML/CDF preprocessing via RforMassSpectrometry (MsExperiment + xcms).

suppressPackageStartupMessages({
  library(ggplot2)
})

source_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(file_arg) > 0L) dirname(normalizePath(file_arg[[1L]], winslash = "/")) else getwd()
  for (cand in c(file.path(sd, "_common.R"), file.path(sd, "..", "..", "..", "lib", "_common.R"))) {
    if (file.exists(cand)) { source(cand, local = FALSE); return(invisible(NULL)) }
  }
  stop("Cannot locate _common.R")
}
source_common()

opts <- parse_cli_args(list(
  list(flag = "--mzml_dir", dest = "mzml_dir", type = "character", required = TRUE,
       help = "Directory containing centroided mzML, mzXML, or netCDF files"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Optional sample metadata TSV/CSV with file/sample and group columns"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = NULL,
       help = "Sample/filename column in metadata (default first column)"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = "group",
       help = "Biological group column in metadata (default group)"),
  list(flag = "--peak_method", dest = "peak_method", type = "character", default = "centwave",
       help = "Peak detection algorithm: centwave (default) or matchedfilter"),
  list(flag = "--ppm", dest = "ppm", type = "double", default = 15.0,
       help = "Maximal tolerated m/z deviation in consecutive scans (ppm, centWave default 15)"),
  list(flag = "--peakwidth_min", dest = "peakwidth_min", type = "double", default = 5.0,
       help = "Minimum chromatographic peak width in seconds (default 5)"),
  list(flag = "--peakwidth_max", dest = "peakwidth_max", type = "double", default = 30.0,
       help = "Maximum chromatographic peak width in seconds (default 30)"),
  list(flag = "--snthresh", dest = "snthresh", type = "double", default = 6.0,
       help = "Signal-to-noise ratio cutoff (default 6)"),
  list(flag = "--noise", dest = "noise", type = "double", default = 1000.0,
       help = "Minimum intensity threshold for centroids (default 1000)"),
  list(flag = "--rt_align", dest = "rt_align", type = "character", default = "obiwarp",
       help = "Retention time alignment method: obiwarp (default), peakgroups, or none"),
  list(flag = "--bw", dest = "bw", type = "double", default = 5.0,
       help = "PeakDensity RT bandwidth in seconds (default 5)"),
  list(flag = "--min_fraction", dest = "min_fraction", type = "double", default = 0.5,
       help = "Minimum fraction of samples in a group for correspondence (default 0.5)"),
  list(flag = "--bin_size", dest = "bin_size", type = "double", default = 0.015,
       help = "m/z bin size in Da for PeakDensity grouping (default 0.015)"),
  list(flag = "--fill_peaks", dest = "fill_peaks", type = "logical", default = TRUE,
       help = "Gap-fill missing peak intensities via ChromPeakAreaParam (default true)"),
  list(flag = "--extract_ms2", dest = "extract_ms2", type = "logical", default = TRUE,
       help = "Extract feature-linked MS2 spectra to ms2_spectra.mgf if present (default true)"),
  list(flag = "--workers", dest = "workers", type = "integer", default = 2L,
       help = "Number of BiocParallel workers (default 2)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", required = TRUE,
       help = "Output directory for feature_table.tsv, xcms_object.rds, and QC plots")
), description = "Preprocess raw LC-MS mzML/mzXML/CDF files with MsExperiment and xcms")

for (pkg in c("xcms", "MsExperiment", "Spectra", "BiocParallel")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    fail(
      sprintf("Required Bioconductor package '%s' is not installed in this R environment.", pkg),
      fix = "Run inside the plugin:metabolomics R environment (environments/r.yaml or environment.yml)."
    )
  }
}

if (!dir.exists(opts$mzml_dir)) {
  fail(sprintf("mzml_dir does not exist: %s", opts$mzml_dir))
}

files <- sort(list.files(
  opts$mzml_dir,
  pattern = "\\.(mzML|mzXML|cdf|nc)$",
  ignore.case = TRUE,
  full.names = TRUE
))
if (length(files) == 0L) {
  fail(sprintf("No .mzML, .mzXML, or .cdf files found in %s", opts$mzml_dir))
}

sample_ids <- sub("\\.(mzML|mzXML|cdf|nc)$", "", basename(files), ignore.case = TRUE)
sdata <- data.frame(
  sample_id = sample_ids,
  file_name = basename(files),
  sample_group = rep("sample", length(files)),
  stringsAsFactors = FALSE
)

if (!is.null(opts$metadata) && nzchar(opts$metadata)) {
  meta <- read_metadata_table(opts$metadata, opts$sample_col)
  mdf <- meta$df
  scol <- meta$sample_col
  m_clean <- sub("\\.(mzML|mzXML|cdf|nc)$", "", basename(as.character(mdf[[scol]])), ignore.case = TRUE)
  idx <- match(sample_ids, m_clean)
  if (all(is.na(idx))) {
    fail("None of the mzML filenames matched sample IDs in metadata.")
  }
  if (any(is.na(idx))) {
    info("WARNING: ", sum(is.na(idx)), " mzML files were not found in metadata and will be labeled 'unknown'.")
  }
  if (opts$group_col %in% colnames(mdf)) {
    gvals <- as.character(mdf[[opts$group_col]][idx])
    gvals[is.na(gvals) | !nzchar(trimws(gvals))] <- "unknown"
    sdata$sample_group <- gvals
  }
  for (cn in setdiff(colnames(mdf), c(scol, "sample_id", "file_name", "sample_group"))) {
    sdata[[cn]] <- mdf[[cn]][idx]
  }
}

dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

# Configure BiocParallel
bp <- if (opts$workers <= 1L || .Platform$OS.type == "windows") {
  BiocParallel::SerialParam()
} else {
  BiocParallel::MulticoreParam(workers = as.integer(opts$workers))
}

info("Reading ", length(files), " MS files via MsExperiment::readMsExperiment()...")
mse <- tryCatch(
  MsExperiment::readMsExperiment(spectraFiles = files, sampleData = sdata),
  error = function(e) fail(paste("readMsExperiment failed:", conditionMessage(e)))
)

# 1. Chromatographic peak detection
info("Running chromatographic peak detection (", opts$peak_method, ")...")
if (tolower(opts$peak_method) == "centwave") {
  cwp <- xcms::CentWaveParam(
    ppm = opts$ppm,
    peakwidth = c(opts$peakwidth_min, opts$peakwidth_max),
    snthresh = opts$snthresh,
    noise = opts$noise,
    prefilter = c(3, max(100, opts$noise)),
    mzdiff = 0.001,
    integrate = 2L
  )
} else if (tolower(opts$peak_method) == "matchedfilter") {
  cwp <- xcms::MatchedFilterParam(
    binSize = opts$bin_size,
    fwhm = opts$peakwidth_max,
    snthresh = opts$snthresh
  )
} else {
  fail(sprintf("Unsupported --peak_method '%s' (use centwave or matchedfilter)", opts$peak_method))
}

xdata <- tryCatch(
  xcms::findChromPeaks(mse, param = cwp, BPPARAM = bp),
  error = function(e) fail(paste("findChromPeaks failed:", conditionMessage(e)))
)
n_chrom_peaks <- nrow(xcms::chromPeaks(xdata))
info("Detected ", n_chrom_peaks, " chromatographic peaks across ", length(files), " samples.")

# 2. Retention time alignment
rt_method <- tolower(opts$rt_align)
if (rt_method == "obiwarp" && length(files) >= 2L) {
  info("Adjusting retention times with Obiwarp...")
  xdata <- tryCatch(
    xcms::adjustRtime(xdata, param = xcms::ObiwarpParam(binSize = 0.6), BPPARAM = bp),
    error = function(e) {
      info("WARNING: Obiwarp RT alignment failed (", conditionMessage(e), "); proceeding without RT adjustment.")
      xdata
    }
  )
} else if (rt_method == "peakgroups" && length(files) >= 2L) {
  info("Running initial correspondence + PeakGroups RT alignment...")
  pdp_init <- xcms::PeakDensityParam(
    sampleGroups = sdata$sample_group,
    minFraction = max(0.5, opts$min_fraction),
    bw = opts$bw * 2,
    binSize = opts$bin_size
  )
  xdata <- xcms::groupChromPeaks(xdata, param = pdp_init)
  xdata <- tryCatch(
    xcms::adjustRtime(xdata, param = xcms::PeakGroupsParam(minFraction = max(0.5, opts$min_fraction))),
    error = function(e) {
      info("WARNING: PeakGroups RT alignment failed (", conditionMessage(e), "); proceeding without RT adjustment.")
      xdata
    }
  )
} else if (rt_method != "none") {
  info("Skipping RT alignment (method=", rt_method, ", n_files=", length(files), ").")
}

# 3. Correspondence (feature grouping)
info("Grouping chromatographic peaks into consensus features (PeakDensityParam)...")
pdp <- xcms::PeakDensityParam(
  sampleGroups = sdata$sample_group,
  bw = opts$bw,
  minFraction = opts$min_fraction,
  binSize = opts$bin_size
)
xdata <- tryCatch(
  xcms::groupChromPeaks(xdata, param = pdp),
  error = function(e) fail(paste("groupChromPeaks failed:", conditionMessage(e)))
)

# 4. Gap filling
if (isTRUE(opts$fill_peaks)) {
  info("Gap-filling missing peak areas (ChromPeakAreaParam)...")
  xdata <- tryCatch(
    xcms::fillChromPeaks(xdata, param = xcms::ChromPeakAreaParam(), BPPARAM = bp),
    error = function(e) {
      info("WARNING: fillChromPeaks failed (", conditionMessage(e), "); exporting unfilled feature matrix.")
      xdata
    }
  )
}

fdef <- as.data.frame(xcms::featureDefinitions(xdata))
fval <- xcms::featureValues(xdata, value = "into", method = "medret")
if (nrow(fdef) == 0L) {
  fail("xcms correspondence produced 0 features. Check --ppm, --peakwidth_min/max, --noise, and --min_fraction.")
}
colnames(fval) <- sample_ids
fids <- rownames(fdef)
if (is.null(fids) || length(fids) != nrow(fdef)) {
  fids <- sprintf("FT%05d", seq_len(nrow(fdef)))
}

feat_table <- cbind(
  data.frame(
    feature_id = fids,
    mz = fdef$mzmed,
    rt = fdef$rtmed,
    stringsAsFactors = FALSE
  ),
  as.data.frame(fval, check.names = FALSE)
)
fdef_out <- cbind(data.frame(feature_id = fids, stringsAsFactors = FALSE), fdef[, setdiff(colnames(fdef), "peakidx"), drop = FALSE])

feat_path <- file.path(opts$output_dir, "feature_table.tsv")
fdef_path <- file.path(opts$output_dir, "feature_definitions.tsv")
rds_path <- file.path(opts$output_dir, "xcms_object.rds")
write_tsv_utf8(feat_table, feat_path)
write_tsv_utf8(fdef_out, fdef_path)
saveRDS(xdata, file = rds_path)

# Optional MS2 extraction
ms2_path <- NULL
n_ms2 <- 0L
if (isTRUE(opts$extract_ms2)) {
  ms_levels <- tryCatch(unique(Spectra::msLevel(Spectra::spectra(xdata))), error = function(e) 1L)
  if (2L %in% ms_levels) {
    info("Extracting feature-linked MS2 spectra...")
    fspec <- tryCatch(
      xcms::featureSpectra(xdata, msLevel = 2L),
      error = function(e) NULL
    )
    if (!is.null(fspec) && length(fspec) > 0L) {
      n_ms2 <- length(fspec)
      ms2_path <- file.path(opts$output_dir, "ms2_spectra.mgf")
      # Write standard MGF directly for maximum portability (no MsBackendMgf requirement)
      p_mz <- Spectra::precursorMz(fspec)
      p_rt <- Spectra::rtime(fspec)
      p_fid <- if ("feature_id" %in% Spectra::spectraVariables(fspec)) {
        Spectra::spectraData(fspec)$feature_id
      } else {
        sprintf("SPEC%05d", seq_len(n_ms2))
      }
      peaks_list <- Spectra::peaksData(fspec)
      con <- file(ms2_path, open = "wt", encoding = "UTF-8")
      for (k in seq_len(n_ms2)) {
        pk <- peaks_list[[k]]
        if (is.null(pk) || nrow(pk) == 0L) next
        writeLines(c(
          "BEGIN IONS",
          paste0("TITLE=", p_fid[[k]]),
          paste0("FEATURE_ID=", p_fid[[k]]),
          sprintf("PEPMASS=%.6f", p_mz[[k]]),
          sprintf("RTINSECONDS=%.2f", p_rt[[k]]),
          sprintf("%.6f %.2f", pk[, 1L], pk[, 2L]),
          "END IONS",
          ""
        ), con)
      }
      close(con)
    }
  }
}

# Diagnostic plot: BPC TIC summary across samples
bpc_plot_path <- file.path(opts$output_dir, "xcms_tic_summary.png")
tic_df <- data.frame(
  sample_id = factor(sample_ids, levels = sample_ids),
  group = sdata$sample_group,
  total_intensity = colSums(fval, na.rm = TRUE),
  n_detected = colSums(!is.na(fval) & fval > 0),
  stringsAsFactors = FALSE
)
p_tic <- ggplot(tic_df, aes(x = sample_id, y = total_intensity, fill = group)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = phi_palette(length(unique(tic_df$group)), "Prism")) +
  labs(title = "xcms Total Feature Intensity per Sample", x = "Sample", y = "Total Feature Area (into)", fill = "Group") +
  theme_phi(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_ggplot(p_tic, bpc_plot_path, width = max(7.0, min(14.0, 0.45 * length(sample_ids) + 3.0)), height = 5.0)

missing_rate <- mean(is.na(fval) | fval <= 0)
artifacts <- list(
  feature_table = write_artifact(
    feat_path, tool = "mb_xcms", title = "xcms quantified feature table",
    inputs = opts$mzml_dir,
    parameters = list(peak_method = opts$peak_method, ppm = opts$ppm, rt_align = opts$rt_align, bw = opts$bw),
    shape = list(rows = nrow(feat_table), cols = ncol(feat_table)),
    scientific_context = list(valueSemantics = "raw_intensity", sampleIds = sample_ids)
  ),
  feature_definitions = write_artifact(fdef_path, tool = "mb_xcms", title = "xcms feature definitions", inputs = opts$mzml_dir),
  xcms_object = write_artifact(rds_path, tool = "mb_xcms", title = "XcmsExperiment RDS object", inputs = opts$mzml_dir),
  tic_plot = write_artifact(bpc_plot_path, tool = "mb_xcms", title = "Sample total feature intensity plot", inputs = opts$mzml_dir)
)
if (!is.null(ms2_path)) {
  artifacts$ms2_spectra <- write_artifact(ms2_path, tool = "mb_xcms", title = "Feature-linked MS2 spectra (MGF)", inputs = opts$mzml_dir)
}

emit(list(
  tool = "mb_xcms",
  n_files = length(files),
  n_chrom_peaks = as.integer(n_chrom_peaks),
  n_features = as.integer(nrow(feat_table)),
  n_ms2_spectra = as.integer(n_ms2),
  missing_rate = round(missing_rate, 4),
  rt_unit = "seconds",
  artifacts = artifacts
))
