#!/usr/bin/env Rscript
# Zero-cold-start in-memory chain runner for seurat-workflow (sc_run_chain).
#
# Runs multiple fragments from assets/fragments/*.R inside a single R process,
# avoiding repeated Rscript/Seurat startup and intermediate .rds serialization I/O.
# Resolves step dependencies and parameter defaults from assets/steps.json.

args <- commandArgs(trailingOnly = FALSE)
here <- sub("^--file=", "", args[startsWith(args, "--file=")])
here <- dirname(if (length(here)) here[[1]] else ".")
source(file.path(here, "_common.R"))
source(file.path(here, "_fragments.R"))

load_steps_registry <- function() {
  path <- file.path(script_dir(), "..", "assets", "steps.json")
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

resolve_steps <- function(registry, requested, include_save) {
  step_order <- vapply(registry$steps, function(s) s$id, character(1))
  req_map <- setNames(
    lapply(registry$steps, function(s) unlist(s$requires %||% list(), use.names = FALSE)),
    step_order
  )
  unknown <- setdiff(requested, step_order)
  if (length(unknown) > 0L) fail("unknown step(s): ", paste(unknown, collapse = ", "))

  needed <- character(0)
  visit <- function(sid) {
    if (sid %in% needed) return(invisible(NULL))
    needed <<- c(needed, sid)
    deps <- req_map[[sid]]
    for (dep in deps) visit(dep)
  }
  for (sid in requested) visit(sid)

  ordered <- step_order[step_order %in% needed & step_order != "save"]
  if (isTRUE(include_save) && "save" %in% step_order) {
    ordered <- c(ordered, "save")
  }
  ordered
}

`%||%` <- function(a, b) if (is.null(a)) b else a

flags <- parse_flags()
registry <- load_steps_registry()

input <- flag_req(flags, "input")
output <- flag_str(flags, "output")
module <- flag_str(flags, "module")
req_steps <- flag_vec(flags, "steps")
config_path <- flag_str(flags, "config")
figures_dir_flag <- flag_str(flags, "figures_dir")
tables_dir_flag <- flag_str(flags, "tables_dir")
checkpoint_after <- flag_vec(flags, "checkpoint_after")
seed_flag <- flag_int(flags, "seed", 42L)
dry_run <- flag_bool(flags, "dry_run", FALSE)

if (!is.null(module) && length(req_steps) > 0L) {
  fail("pass either --module or --steps, not both")
}
if (is.null(module) && length(req_steps) == 0L) {
  fail("pass either --module (4/5/6/8/9/10/11) or --steps")
}

if (!is.null(module)) {
  if (!module %in% names(registry$presets)) {
    fail("unknown --module ", module, "; available: ", paste(names(registry$presets), collapse = ", "))
  }
  requested <- unlist(registry$presets[[module]]$steps, use.names = FALSE)
} else {
  requested <- req_steps
}

config_overrides <- list()
if (!is.null(config_path)) {
  if (!file.exists(config_path)) fail("config file not found: ", config_path)
  config_overrides <- tryCatch(
    jsonlite::fromJSON(config_path, simplifyVector = TRUE),
    error = function(e) fail("invalid config JSON: ", conditionMessage(e))
  )
  if (!is.list(config_overrides)) fail("config JSON must be an object")
}

resolved_steps <- resolve_steps(registry, requested, include_save = !is.null(output))
non_setup <- setdiff(resolved_steps, c("setup", "load", "save"))
skipped_cold_starts <- max(0L, length(non_setup) - 1L)

if (isTRUE(dry_run)) {
  emit(list(
    input = input,
    output = output,
    dry_run = TRUE,
    module = if (!is.null(module)) suppressWarnings(as.integer(module)) else NULL,
    resolved_steps = chr(resolved_steps),
    executed_steps = chr(character(0)),
    checkpoints_written = chr(character(0)),
    skipped_cold_starts = skipped_cold_starts,
    figures = chr(character(0)),
    notes = chr("dry_run enabled: no fragments were executed")
  ))
  quit(status = 0, save = "no")
}

# Populate config globals in globalenv() from steps.json defaults + overrides
for (pname in names(registry$parameters)) {
  val <- registry$parameters[[pname]]$default
  if (is.list(val) && length(val) > 0L && all(vapply(val, is.atomic, logical(1)))) {
    val <- unlist(val, use.names = FALSE)
  }
  assign(pname, val, envir = globalenv())
}
for (pname in names(config_overrides)) {
  assign(pname, config_overrides[[pname]], envir = globalenv())
}

data_path <- input
output_object <- output
if (!is.null(figures_dir_flag)) figures_dir <- figures_dir_flag
if (!is.null(tables_dir_flag)) tables_dir <- tables_dir_flag
if (is.null(config_overrides$seed)) seed <- seed_flag
if (!exists("project_name", envir = globalenv()) || is.null(project_name)) project_name <- "phi"

require_seurat()
tool_input <- input
tool_output <- NULL

t0 <- proc.time()[["elapsed"]]
per_step_ms <- list()
executed <- character(0)
checkpoints_written <- character(0)
ckpt_dir <- if (!is.null(output)) dirname(normalizePath(output, mustWork = FALSE)) else getwd()

sink(stderr())
for (step in resolved_steps) {
  st0 <- proc.time()[["elapsed"]]
  run_fragments(step)
  per_step_ms[[step]] <- as.integer(round((proc.time()[["elapsed"]] - st0) * 1000))
  executed <- c(executed, step)
  if (step %in% checkpoint_after && exists("obj", envir = globalenv())) {
    ckpt_path <- file.path(ckpt_dir, paste0("checkpoint_", step, ".rds"))
    write_object(get("obj", envir = globalenv()), ckpt_path)
    checkpoints_written <- c(checkpoints_written, ckpt_path)
  }
}
sink()

if (!is.null(output) && file.exists(output)) tool_output <- output
elapsed_ms <- as.integer(round((proc.time()[["elapsed"]] - t0) * 1000))

shape <- NULL
if (exists("obj", envir = globalenv())) {
  cur_obj <- get("obj", envir = globalenv())
  shape <- list(cells = as.integer(ncol(cur_obj)), genes = as.integer(nrow(cur_obj)))
}

figs <- character(0)
if (exists("figure_paths", envir = globalenv())) {
  fp <- unlist(get("figure_paths", envir = globalenv()), use.names = FALSE)
  figs <- fp[is.character(fp) & nzchar(fp) & file.exists(fp)]
}

notes_out <- if (exists("analysis_notes", envir = globalenv())) {
  get("analysis_notes", envir = globalenv())
} else {
  character(0)
}

emb_out <- if (exists("embeddings", envir = globalenv())) {
  get("embeddings", envir = globalenv())
} else {
  character(0)
}

emit(list(
  input = tool_input,
  output = tool_output,
  dry_run = FALSE,
  module = if (!is.null(module)) suppressWarnings(as.integer(module)) else NULL,
  resolved_steps = chr(resolved_steps),
  executed_steps = chr(executed),
  checkpoints_written = chr(checkpoints_written),
  skipped_cold_starts = skipped_cold_starts,
  elapsed_ms = elapsed_ms,
  per_step_ms = per_step_ms,
  shape = shape,
  embeddings = chr(emb_out),
  figures = chr(figs),
  notes = chr(notes_out)
))
