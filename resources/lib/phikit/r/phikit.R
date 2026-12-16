# Shared Phi R runtime library (phikit v1.0.0)
# Pure base R + jsonlite (optional digest/openssl for streaming SHA-256).

PHIKIT_VERSION <- "1.0.0"

.phikit_hash_cache <- new.env(parent = emptyenv())

phikit_info <- function(msg) {
  cat(paste0(as.character(msg), "\n"), file = stderr())
}

phikit_emit <- function(obj, exit_code = 0L) {
  json_str <- jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null", na = "null", digits = NA)
  cat(paste0(json_str, "\n"))
  quit(save = "no", status = as.integer(exit_code))
}

phikit_fail <- function(msg, code = NULL, fix = NULL, details = NULL, exit_code = 1L) {
  body <- list(error = as.character(msg))
  if (!is.null(code)) body$code <- as.character(code)
  if (!is.null(fix)) body$fix <- as.character(fix)
  if (!is.null(details)) body$details <- details
  phikit_emit(body, exit_code = exit_code)
}

phikit_bh_fdr <- function(pvals) {
  stats::p.adjust(as.numeric(pvals), method = "BH")
}

phikit_file_sha256 <- function(path, max_bytes = NULL) {
  if (is.null(max_bytes)) {
    env_val <- Sys.getenv("PHI_HASH_MAX_BYTES", unset = "")
    max_bytes <- if (nzchar(env_val)) suppressWarnings(as.numeric(env_val)) else 2 * 1024^3
    if (is.na(max_bytes)) max_bytes <- 2 * 1024^3
  }
  fi <- file.info(path)
  if (is.na(fi$size) || fi$size > max_bytes) {
    return(NULL)
  }
  key <- paste(normalizePath(path, winslash = "/", mustWork = FALSE), fi$size, as.numeric(fi$mtime), sep = "|")
  if (exists(key, envir = .phikit_hash_cache, inherits = FALSE)) {
    return(get(key, envir = .phikit_hash_cache, inherits = FALSE))
  }
  digest_hex <- NULL
  if (requireNamespace("openssl", quietly = TRUE)) {
    con <- file(path, open = "rb")
    on.exit(close(con), add = TRUE)
    digest_hex <- paste0(unclass(as.character(openssl::sha256(con))), collapse = "")
  } else if (requireNamespace("digest", quietly = TRUE)) {
    digest_hex <- digest::digest(file = path, algo = "sha256", serialize = FALSE)
  }
  if (!is.null(digest_hex)) {
    assign(key, digest_hex, envir = .phikit_hash_cache)
  }
  digest_hex
}

phikit_artifact_meta <- function(path) {
  ext <- tolower(tools::file_ext(path))
  switch(ext,
    png = list(kind = "figure", mediaType = "image/png", format = "png"),
    pdf = list(kind = "figure", mediaType = "application/pdf", format = "pdf"),
    svg = list(kind = "figure", mediaType = "image/svg+xml", format = "svg"),
    tsv = list(kind = "table", mediaType = "text/tab-separated-values"),
    maf = list(kind = "table", mediaType = "text/tab-separated-values"),
    gmt = list(kind = "table", mediaType = "text/tab-separated-values"),
    csv = list(kind = "table", mediaType = "text/csv"),
    html = list(kind = "report", mediaType = "text/html"),
    htm = list(kind = "report", mediaType = "text/html"),
    md = list(kind = "report", mediaType = "text/markdown"),
    pdb = list(kind = "structure", mediaType = "chemical/x-pdb"),
    cif = list(kind = "structure", mediaType = "chemical/x-mmcif"),
    mmcif = list(kind = "structure", mediaType = "chemical/x-mmcif"),
    sdf = list(kind = "molecule", mediaType = "chemical/x-mdl-sdfile"),
    mol2 = list(kind = "molecule", mediaType = "chemical/x-mol2"),
    graphml = list(kind = "network", mediaType = "application/graphml+xml"),
    gml = list(kind = "network", mediaType = "text/plain"),
    stop(sprintf("unsupported artifact extension: .%s", ext))
  )
}

phikit_write_artifact <- function(path, tool, title, skill = NULL, inputs = character(0),
                                  parameters = NULL, shape = NULL, scientific_context = NULL) {
  meta <- phikit_artifact_meta(path)
  prov <- list(
    createdAt = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    tool = as.character(tool)
  )
  if (!is.null(skill)) prov$skill <- as.character(skill)
  if (!is.null(parameters)) prov$parameters <- parameters

  desc <- list(
    contractVersion = "1.0.0",
    kind = meta$kind,
    file = basename(path),
    mediaType = meta$mediaType,
    title = substr(as.character(title), 1L, 200L),
    provenance = prov
  )
  if (identical(meta$kind, "figure")) {
    desc$figure <- list(format = meta$format)
  } else if (identical(meta$kind, "table") && !is.null(shape)) {
    desc$table <- list(rows = as.integer(shape[[1]]), columns = as.integer(shape[[2]]))
  }
  if (!is.null(scientific_context)) {
    desc[["x-scientificContext"]] <- scientific_context
  }

  cwd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  prov_inputs <- list()
  skipped <- FALSE
  for (ip in inputs) {
    abs_ip <- normalizePath(ip, winslash = "/", mustWork = FALSE)
    prefix <- paste0(cwd, "/")
    if (!startsWith(abs_ip, prefix)) next
    rel <- substring(abs_ip, nchar(prefix) + 1L)
    entry <- list(path = rel)
    if (file.exists(ip)) {
      h <- phikit_file_sha256(ip)
      if (!is.null(h)) entry$sha256 <- h else skipped <- TRUE
    }
    prov_inputs[[length(prov_inputs) + 1L]] <- entry
  }
  if (length(prov_inputs) > 0L) desc$provenance$inputs <- prov_inputs
  if (skipped) desc[["x-hash"]] <- "skipped-large"

  target <- paste0(path, ".phi-artifact.json")
  tmp <- paste0(target, ".tmp")
  writeLines(jsonlite::toJSON(desc, auto_unbox = TRUE, pretty = TRUE, null = "null"), tmp, useBytes = TRUE)
  file.rename(tmp, target)
  invisible(path)
}
