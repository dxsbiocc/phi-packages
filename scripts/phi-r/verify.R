# Checks a materialized library against its lock using only base R.
#
# Modes:
#   ci     - checks all package paths/versions, loads EVERY namespace (catches C ABI
#            mismatches like Matrix/irlba), and checks for system R leaks on macOS.
#   client - checks all package paths/versions (fast), loads only root packages
#            (avoids ~40s cold dylib verification overhead on user machines).
#
# Usage:
#   Rscript --vanilla scripts/phi-r/verify.R <expected.tsv> <library> <R version> [ci|client] [roots.txt]

args <- commandArgs(TRUE)
if (length(args) < 3) {
    stop("usage: Rscript --vanilla verify.R <expected.tsv> <library> <R version> [ci|client] [roots.txt]")
}
expected <- read.delim(args[[1]], header = FALSE, colClasses = "character",
                       col.names = c("package", "version", "where"))
norm_path <- function(x) {
    p <- normalizePath(x, winslash = "/", mustWork = FALSE)
    if (.Platform$OS.type == "windows") tolower(p) else p
}
env_lib <- norm_path(args[[2]])
r_lib <- norm_path(.Library)
mode <- if (length(args) >= 4) args[[4]] else "ci"
if (!mode %in% c("ci", "client")) stop("mode must be 'ci' or 'client'")
if (mode == "client" && (length(args) < 5 || !file.exists(args[[5]]))) {
    stop("client mode requires an existing roots.txt path as the 5th argument")
}
roots <- if (length(args) >= 5 && file.exists(args[[5]])) {
    trimws(readLines(args[[5]], warn = FALSE))
} else {
    expected$package
}
roots <- intersect(roots[nzchar(roots)], expected$package)
problems <- character()

if (as.character(getRversion()) != args[[3]]) {
    problems <- c(problems, sprintf("running R %s, lock pins %s", getRversion(), args[[3]]))
}
if (norm_path(.libPaths()[[1]]) != env_lib) {
    problems <- c(problems, sprintf("first library is %s, not the environment", .libPaths()[[1]]))
}
for (i in seq_len(nrow(expected))) {
    p <- expected$package[[i]]
    loc <- find.package(p, quiet = TRUE)
    if (!length(loc)) {
        problems <- c(problems, sprintf("%s: not installed", p))
        next
    }
    want <- if (expected$where[[i]] == "env") env_lib else r_lib
    got <- norm_path(dirname(loc))
    version <- read.dcf(file.path(loc, "DESCRIPTION"), fields = "Version")[1, 1]
    if (got != want) problems <- c(problems, sprintf("%s: found in %s, expected %s", p, got, want))
    if (version != expected$version[[i]]) {
        problems <- c(problems, sprintf("%s: version %s, lock says %s", p, version, expected$version[[i]]))
    }
}

to_load <- if (mode == "ci") expected$package else roots
t0 <- proc.time()[["elapsed"]]
for (p in to_load) {
    err <- tryCatch({
        loadNamespace(p)
        NULL
    }, error = conditionMessage)
    if (!is.null(err)) problems <- c(problems, sprintf("%s: loadNamespace failed: %s", p, err))
}
load_s <- proc.time()[["elapsed"]] - t0

for (ns in setdiff(loadedNamespaces(), "base")) {
    path <- norm_path(getNamespaceInfo(ns, "path"))
    linked <- file.path(env_lib, ns)
    ok <- (file.exists(linked) && norm_path(linked) == path) || norm_path(dirname(path)) == r_lib
    if (!ok) problems <- c(problems, sprintf("%s loaded from %s", ns, path))
}

if (mode == "ci" && Sys.info()[["sysname"]] == "Darwin") {
    maps <- system(paste("/usr/sbin/lsof -p", Sys.getpid()), intern = TRUE)
    images <- sub(".* (/.*)$", "\\1", grep("[.](dylib|so)$|/exec/R$", maps, value = TRUE))
    home <- normalizePath(R.home())
    if (!startsWith(home, "/Library/Frameworks/R.framework")) {
        leaked <- images[startsWith(images, "/Library/Frameworks/R.framework")]
        problems <- c(problems, sprintf("image mapped from system R: %s", leaked))
    }
}

cat(sprintf("verify[%s]: %d packages checked, %d/%d namespaces loaded in %.1fs, %d problems\n",
            mode, nrow(expected), length(loadedNamespaces()), length(to_load), load_s, length(problems)))
if (length(problems)) {
    cat(problems, sep = "\n")
    quit(status = 1)
}
