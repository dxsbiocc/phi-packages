#!/usr/bin/env Rscript
# Shared helpers for bulk-rna-seq R/Bioconductor scripts.
# Uses optparse for CLI parsing and phikit.R for JSON envelope + artifact provenance.

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
})

# --- Path & phikit bootstrap ------------------------------------------------

script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[startsWith(args, "--file=")])
  if (length(file_arg) == 0L) return(getwd())
  normalizePath(dirname(file_arg[[1L]]), winslash = "/", mustWork = FALSE)
}

.find_phikit <- function() {
  cur <- script_dir()
  for (i in seq_len(8L)) {
    cand <- file.path(cur, "resources", "lib", "phikit", "r", "phikit.R")
    if (file.exists(cand)) return(cand)
    cand2 <- file.path(cur, "lib", "phikit", "r", "phikit.R")
    if (file.exists(cand2)) return(cand2)
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

.phikit_path <- .find_phikit()
if (!is.null(.phikit_path)) {
  source(.phikit_path, local = FALSE)
}

info <- function(...) {
  cat(paste0("[rna] ", paste0(..., collapse = ""), "\n"), file = stderr())
}

emit <- function(obj, exit_code = 0L) {
  if (exists("phikit_emit", mode = "function")) {
    phikit_emit(obj, exit_code = exit_code)
  } else {
    cat(paste0(jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null", na = "null", digits = NA), "\n"))
    quit(save = "no", status = as.integer(exit_code))
  }
}

fail <- function(msg, code = NULL, fix = NULL, details = NULL, exit_code = 1L) {
  info("ERROR: ", msg)
  if (exists("phikit_fail", mode = "function")) {
    phikit_fail(msg, code = code, fix = fix, details = details, exit_code = exit_code)
  } else {
    emit(list(error = as.character(msg)), exit_code = exit_code)
  }
}

bh_fdr <- function(pvals) {
  stats::p.adjust(as.numeric(pvals), method = "BH")
}

file_sha256 <- function(path) {
  if (exists("phikit_file_sha256", mode = "function")) {
    h <- phikit_file_sha256(path)
    if (!is.null(h)) return(paste0(unclass(as.character(h)), collapse = ""))
  }
  if (requireNamespace("openssl", quietly = TRUE)) {
    con <- file(path, open = "rb")
    on.exit(close(con), add = TRUE)
    return(paste0(unclass(as.character(openssl::sha256(con))), collapse = ""))
  }
  if (requireNamespace("digest", quietly = TRUE)) {
    return(as.character(digest::digest(file = path, algo = "sha256", serialize = FALSE)))
  }
  NA_character_
}

.infer_skill_name <- function() {
  sd <- script_dir()
  if (basename(sd) == "scripts") {
    return(basename(dirname(sd)))
  }
  "bulk-rna-seq"
}

write_artifact <- function(path, tool, title, skill = .infer_skill_name(),
                           inputs = character(0), parameters = NULL,
                           shape = NULL, scientific_context = NULL) {
  inputs <- inputs[!is.na(inputs) & nzchar(inputs)]
  if (exists("phikit_write_artifact", mode = "function")) {
    return(phikit_write_artifact(
      path = path, tool = tool, title = title, skill = skill,
      inputs = inputs, parameters = parameters,
      shape = shape, scientific_context = scientific_context
    ))
  }
  as.character(path)
}

# --- CLI argument parsing (optparse primary) --------------------------------

as_bool <- function(val, default = FALSE) {
  if (is.null(val) || length(val) == 0L || is.na(val)) return(default)
  if (is.logical(val)) return(isTRUE(val))
  s <- tolower(trimws(as.character(val[[1L]])))
  if (s %in% c("true", "1", "yes", "y", "t")) return(TRUE)
  if (s %in% c("false", "0", "no", "n", "f")) return(FALSE)
  default
}

split_csv_arg <- function(val) {
  if (is.null(val) || length(val) == 0L) return(character(0))
  out <- unlist(strsplit(as.character(val), ",", fixed = TRUE), use.names = FALSE)
  out <- trimws(out)
  out[nzchar(out)]
}

# option_specs: list of list(flag="--name", dest="name", type="character"|"integer"|"double"|"logical",
#                            default=NULL, required=FALSE, multiple=FALSE, help="")
parse_cli_args <- function(option_specs, description = "", raw_args = commandArgs(trailingOnly = TRUE)) {
  spec_by_flag <- list()
  for (sp in option_specs) {
    spec_by_flag[[sp$flag]] <- sp
  }

  # Normalize repeatable flags and --flag true/false forms before optparse
  multi_values <- list()
  cleaned_args <- character(0)
  i <- 1L
  n <- length(raw_args)
  while (i <= n) {
    tok <- raw_args[[i]]
    if (startsWith(tok, "--") && grepl("=", tok, fixed = TRUE)) {
      eq <- regexpr("=", tok, fixed = TRUE)[[1L]]
      fl <- substr(tok, 1L, eq - 1L)
      vl <- substr(tok, eq + 1L, nchar(tok))
      sp <- spec_by_flag[[fl]]
      if (!is.null(sp) && isTRUE(sp$multiple)) {
        multi_values[[sp$dest]] <- c(multi_values[[sp$dest]], vl)
      } else {
        cleaned_args <- c(cleaned_args, fl, vl)
      }
      i <- i + 1L
      next
    }
    sp <- spec_by_flag[[tok]]
    if (!is.null(sp) && isTRUE(sp$multiple)) {
      # Consume one or more non-flag values following a repeatable flag
      i <- i + 1L
      while (i <= n && !startsWith(raw_args[[i]], "--")) {
        multi_values[[sp$dest]] <- c(multi_values[[sp$dest]], raw_args[[i]])
        i <- i + 1L
      }
      next
    }
    if (!is.null(sp) && identical(sp$type, "logical")) {
      if (i < n && tolower(raw_args[[i + 1L]]) %in% c("true", "false", "1", "0", "yes", "no")) {
        cleaned_args <- c(cleaned_args, tok, raw_args[[i + 1L]])
        i <- i + 2L
      } else {
        cleaned_args <- c(cleaned_args, tok, "true")
        i <- i + 1L
      }
      next
    }
    cleaned_args <- c(cleaned_args, tok)
    i <- i + 1L
  }

  parsed <- list()
  if (requireNamespace("optparse", quietly = TRUE)) {
    opt_list <- lapply(option_specs, function(sp) {
      tp <- if (identical(sp$type, "logical") || isTRUE(sp$multiple)) "character" else (sp$type %||% "character")
      def <- if (identical(sp$type, "logical")) {
        if (is.null(sp$default)) NULL else ifelse(isTRUE(sp$default), "true", "false")
      } else if (isTRUE(sp$multiple)) {
        NULL
      } else {
        sp$default
      }
      optparse::make_option(
        opt_str = sp$flag,
        type = tp,
        default = def,
        dest = sp$dest,
        help = sp$help %||% ""
      )
    })
    parser <- optparse::OptionParser(option_list = opt_list, description = description)
    parsed <- tryCatch(
      optparse::parse_args(parser, args = cleaned_args),
      error = function(e) fail(paste("CLI argument error:", conditionMessage(e)))
    )
  } else {
    # Lightweight fallback when optparse is absent in a local dev R environment
    for (sp in option_specs) {
      parsed[sp$dest] <- list(sp$default)
    }
    j <- 1L
    m <- length(cleaned_args)
    while (j <= m) {
      tok <- cleaned_args[[j]]
      if (tok %in% c("-h", "--help")) {
        cat(description, "\n", file = stderr())
        quit(save = "no", status = 0L)
      }
      sp <- spec_by_flag[[tok]]
      if (is.null(sp)) {
        fail(paste("Unknown CLI option:", tok))
      }
      if (j == m) fail(paste("Missing value for option:", tok))
      val <- cleaned_args[[j + 1L]]
      parsed[[sp$dest]] <- val
      j <- j + 2L
    }
  }

  # Coerce types, merge repeatable flags, validate required options, and ensure
  # every declared dest exists as an exact key (prevents R list $ partial matching!)
  for (sp in option_specs) {
    d <- sp$dest
    if (!(d %in% names(parsed))) {
      parsed[d] <- list(NULL)
    }
    val_d <- parsed[[d]]
    if (isTRUE(sp$multiple)) {
      vals <- multi_values[[d]]
      if (is.null(vals) && !is.null(val_d)) vals <- as.character(val_d)
      parsed[d] <- list(if (is.null(vals)) character(0) else as.character(vals))
    } else if (identical(sp$type, "logical")) {
      parsed[d] <- list(as_bool(val_d, default = isTRUE(sp$default)))
    } else if (identical(sp$type, "integer") && !is.null(val_d)) {
      v <- suppressWarnings(as.integer(val_d))
      if (is.na(v)) fail(sprintf("Option %s expects an integer, got '%s'", sp$flag, as.character(val_d)))
      parsed[d] <- list(v)
    } else if (identical(sp$type, "double") && !is.null(val_d)) {
      v <- suppressWarnings(as.numeric(val_d))
      if (is.na(v)) fail(sprintf("Option %s expects a number, got '%s'", sp$flag, as.character(val_d)))
      parsed[d] <- list(v)
    }
    if (isTRUE(sp$required)) {
      v <- parsed[[d]]
      if (is.null(v) || length(v) == 0L || (is.character(v) && all(!nzchar(v)))) {
        fail(sprintf("Missing required option: %s", sp$flag))
      }
    }
  }
  parsed
}

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0L) b else a
}

# --- Data I/O helpers -------------------------------------------------------

read_table_auto <- function(path) {
  if (!file.exists(path)) fail(paste("Input file not found:", path))
  df <- tryCatch(
    data.table::fread(path, data.table = FALSE, check.names = FALSE, na.strings = c("", "NA", "NaN", "null", "NULL")),
    error = function(e) fail(paste("Failed to read table", path, ":", conditionMessage(e)))
  )
  if (nrow(df) == 0L || ncol(df) == 0L) fail(paste("Empty table:", path))
  df
}

read_expression_matrix <- function(path) {
  df <- read_table_auto(path)
  if (ncol(df) < 2L) fail(paste("Expression matrix must have gene ID column + >=1 sample columns:", path))
  genes <- trimws(as.character(df[[1L]]))
  keep <- !is.na(genes) & nzchar(genes)
  df <- df[keep, , drop = FALSE]
  genes <- genes[keep]
  sample_cols <- colnames(df)[-1L]
  mat <- do.call(cbind, lapply(df[, -1L, drop = FALSE], function(x) suppressWarnings(as.numeric(x))))
  if (!is.matrix(mat)) mat <- matrix(mat, nrow = nrow(df))
  colnames(mat) <- sample_cols
  rownames(mat) <- genes
  if (any(duplicated(genes))) {
    # Sum duplicates ONLY for raw counts; average duplicates for TPM/FPKM/log/microarray
    vk <- infer_value_kind(mat)
    dt <- data.table::as.data.table(mat)
    dt[, .gene_id := genes]
    if (identical(vk, "raw_counts")) {
      agg <- dt[, lapply(.SD, function(x) sum(x, na.rm = TRUE)), by = .gene_id]
    } else {
      agg <- dt[, lapply(.SD, function(x) mean(x, na.rm = TRUE)), by = .gene_id]
    }
    genes_u <- agg$.gene_id
    mat <- as.matrix(agg[, -1L, with = FALSE])
    rownames(mat) <- genes_u
  }
  mat
}

read_metadata_table <- function(path, sample_col = NULL) {
  df <- read_table_auto(path)
  scol <- if (!is.null(sample_col) && nzchar(sample_col)) sample_col else colnames(df)[[1L]]
  if (!(scol %in% colnames(df))) {
    fail(sprintf("sample_col '%s' not found in metadata columns: %s", scol, paste(colnames(df), collapse = ", ")))
  }
  df[[scol]] <- trimws(as.character(df[[scol]]))
  list(df = df, sample_col = scol)
}

read_de_table <- function(path) {
  df <- read_table_auto(path)
  cols <- colnames(df)
  lower <- tolower(cols)

  pick_col <- function(cands, required = FALSE, label = "") {
    for (c in cands) {
      idx <- which(lower == tolower(c))
      if (length(idx) > 0L) return(cols[[idx[[1L]]]])
    }
    if (required) fail(sprintf("DE table '%s' missing required %s column (found: %s)", path, label, paste(cols, collapse = ", ")))
    NULL
  }

  gene_col <- pick_col(c("gene", "gene_id", "gene_symbol", "symbol", "id", "feature", "hgnc_symbol", "V1", ""), required = FALSE)
  if (is.null(gene_col)) gene_col <- cols[[1L]]
  lfc_col <- pick_col(c("log2foldchange", "log2fc", "logfc", "lfc", "avg_log2fc"), required = TRUE, label = "log2FC")
  pval_col <- pick_col(c("pvalue", "pval", "p_val", "p.value", "p"), required = FALSE)
  padj_col <- pick_col(c("padj", "fdr", "adj.p.val", "p_val_adj", "qvalue", "q_value", "bh"), required = FALSE)
  stat_col <- pick_col(c("stat", "t", "z", "wald", "f", "lr", "score"), required = FALSE)
  base_col <- pick_col(c("basemean", "aveexpr", "logcpm", "mean_expr"), required = FALSE)

  out <- data.frame(
    gene = trimws(as.character(df[[gene_col]])),
    log2fc = suppressWarnings(as.numeric(df[[lfc_col]])),
    stringsAsFactors = FALSE
  )
  out$pvalue <- if (!is.null(pval_col)) suppressWarnings(as.numeric(df[[pval_col]])) else NA_real_
  out$padj <- if (!is.null(padj_col)) {
    suppressWarnings(as.numeric(df[[padj_col]]))
  } else if (!all(is.na(out$pvalue))) {
    bh_fdr(out$pvalue)
  } else {
    NA_real_
  }
  if (!is.null(stat_col)) {
    out$stat <- suppressWarnings(as.numeric(df[[stat_col]]))
  } else if (!all(is.na(out$pvalue))) {
    p_clip <- pmax(pmin(out$pvalue, 1.0 - 1e-15), 1e-300)
    out$stat <- sign(out$log2fc) * stats::qnorm(1.0 - p_clip / 2.0)
  } else {
    out$stat <- out$log2fc
  }
  if (!is.null(base_col)) {
    out$baseMean <- suppressWarnings(as.numeric(df[[base_col]]))
  }
  out <- out[!is.na(out$gene) & nzchar(out$gene) & is.finite(out$log2fc), , drop = FALSE]
  # Deduplicate genes keeping smallest padj/pvalue or largest |stat|
  if (any(duplicated(out$gene))) {
    ord <- order(ifelse(is.na(out$padj), 1, out$padj), -abs(ifelse(is.na(out$stat), out$log2fc, out$stat)))
    out <- out[ord, , drop = FALSE]
    out <- out[!duplicated(out$gene), , drop = FALSE]
  }
  rownames(out) <- NULL
  out
}

read_gmt <- function(path) {
  if (!file.exists(path)) fail(paste("GMT file not found:", path))
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  sets <- list()
  for (ln in lines) {
    ln <- trimws(ln)
    if (!nzchar(ln) || startsWith(ln, "#")) next
    parts <- strsplit(ln, "\t", fixed = TRUE)[[1L]]
    if (length(parts) < 3L) next
    gs_name <- trimws(parts[[1L]])
    genes <- unique(trimws(parts[3L:length(parts)]))
    genes <- genes[nzchar(genes)]
    if (nzchar(gs_name) && length(genes) > 0L) {
      sets[[gs_name]] <- genes
    }
  }
  if (length(sets) == 0L) fail(paste("No valid gene sets parsed from GMT:", path))
  sets
}

write_tsv_utf8 <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(df, file = path, sep = "\t", quote = FALSE, na = "NA")
}

# --- Expression scale & edgeR TMM normalization -----------------------------

infer_value_kind <- function(mat) {
  vals <- as.numeric(mat)
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0L) return("unknown")
  min_v <- min(vals)
  max_v <- max(vals)
  is_nonneg_int <- (min_v >= 0) && all(abs(vals - round(vals)) < 1e-6)
  if (is_nonneg_int && max_v >= 20) return("raw_counts")
  if (min_v < 0 || max_v <= 35) return("log_normalized")
  "linear_normalized"
}

to_log2_cpm <- function(mat, value_kind = NULL) {
  if (is.null(value_kind)) value_kind <- infer_value_kind(mat)
  if (identical(value_kind, "log_normalized")) {
    out <- mat
    out[!is.finite(out)] <- 0
    return(out)
  }
  m <- mat
  m[!is.finite(m) | m < 0] <- 0
  # Already length/library-normalized linear scales (TPM/FPKM): log2(x + 1) directly, do not re-run TMM+CPM
  if (identical(value_kind, "linear_normalized")) {
    return(log2(m + 1))
  }
  if (requireNamespace("edgeR", quietly = TRUE)) {
    dge <- edgeR::DGEList(counts = m)
    dge <- tryCatch(edgeR::calcNormFactors(dge, method = "TMM"), error = function(e) dge)
    return(edgeR::cpm(dge, log = TRUE, prior.count = 1))
  }
  lib <- colSums(m)
  lib[lib <= 0] <- 1
  cpm <- sweep(m, 2L, lib, "/") * 1e6
  log2(cpm + 1)
}

# --- Plotting helpers (aligned with visualization plugin: ggprism + Qualitative.Safe/Prism) ---

if (!interactive() && identical(grDevices::dev.cur(), 1L)) {
  grDevices::pdf(nullfile())
}

PHI_PALETTE_SAFE <- c(
  "#88ccee", "#cc6677", "#ddcc77", "#117733", "#332288", "#aa4499",
  "#44aa99", "#999933", "#882255", "#661100", "#6699cc", "#888888"
)

PHI_PALETTE_PRISM <- c(
  "#5f4690", "#1d6996", "#38a6a5", "#0f8554", "#73af48", "#edad08",
  "#e17c05", "#cc503e", "#94346e", "#6f4070", "#994e95"
)

PHI_DE_COLORS <- c(up = "#cc503e", down = "#1d6996", ns = "grey75")
PHI_QUADRANT_COLORS <- c(
  concordant_up = "#66c2a5",
  concordant_down = "#f46d43",
  discordant = "#d53e4f",
  single_modality = "#3288bd",
  ns = "grey75"
)

.find_viz_colors_json <- function() {
  cur <- script_dir()
  for (i in seq_len(8L)) {
    cand <- file.path(cur, "resources", "plugins", "visualization", "skills", "omics-visualization", "references", "palettes", "colors.json")
    if (file.exists(cand)) return(cand)
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  NULL
}

phi_palette <- function(n, name = "Prism") {
  n <- max(1L, as.integer(n))
  pool <- if (identical(name, "Safe")) PHI_PALETTE_SAFE else PHI_PALETTE_PRISM
  cpath <- .find_viz_colors_json()
  if (!is.null(cpath)) {
    lib <- tryCatch(jsonlite::fromJSON(cpath, simplifyVector = TRUE), error = function(e) NULL)
    if (!is.null(lib$Qualitative) && !is.null(lib$Qualitative[[name]])) {
      pool <- unname(as.character(lib$Qualitative[[name]]))
    }
  }
  full <- unique(c(pool, PHI_PALETTE_PRISM, PHI_PALETTE_SAFE))
  if (n <= length(full)) full[seq_len(n)] else grDevices::colorRampPalette(full)(n)
}

theme_phi <- function(base_size = 11, border = TRUE) {
  if (requireNamespace("ggprism", quietly = TRUE)) {
    ggprism::theme_prism(base_size = base_size, border = border) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0.5),
        plot.subtitle = ggplot2::element_text(size = base_size - 1, hjust = 0.5, colour = "#475569"),
        legend.title = ggplot2::element_text(face = "bold", size = base_size - 1),
        legend.text = ggplot2::element_text(size = base_size - 1.5),
        legend.position = "right"
      )
  } else {
    ggplot2::theme_classic(base_size = base_size) +
      ggplot2::theme(
        panel.border = if (border) ggplot2::element_rect(colour = "black", fill = NA, linewidth = 0.8) else ggplot2::element_blank(),
        plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0.5),
        axis.title = ggplot2::element_text(face = "bold"),
        legend.position = "right"
      )
  }
}

save_ggplot <- function(plot_obj, path, width = 7.5, height = 5.4, dpi = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ggplot2::ggsave(filename = path, plot = plot_obj, width = width, height = height,
                    dpi = dpi, device = ragg::agg_png, bg = "white")
  } else {
    ggplot2::ggsave(filename = path, plot = plot_obj, width = width, height = height,
                    dpi = dpi, bg = "white")
  }
}

open_png_device <- function(path, width = 7.5, height = 5.8, res = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(filename = path, width = width, height = height, units = "in", res = res, background = "white")
  } else {
    grDevices::png(filename = path, width = width, height = height, units = "in", res = res, bg = "white")
  }
}
