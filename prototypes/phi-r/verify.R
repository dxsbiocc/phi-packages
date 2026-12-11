# Checks a materialized library against its lock using only base R: every package
# resolves to the expected library and version, every namespace loads, and nothing is
# loaded from outside the environment library or R's own library.
#
# Usage: Rscript --vanilla verify.R <expected.tsv> <library> <R version>

args <- commandArgs(TRUE)
expected <- read.delim(args[[1]], header = FALSE, colClasses = "character",
                       col.names = c("package", "version", "where"))
env_lib <- normalizePath(args[[2]])
r_lib <- normalizePath(.Library)
problems <- character()

if (as.character(getRversion()) != args[[3]]) {
    problems <- c(problems, sprintf("running R %s, lock pins %s", getRversion(), args[[3]]))
}
if (normalizePath(.libPaths()[[1]]) != env_lib) {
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
    got <- normalizePath(dirname(loc))
    version <- read.dcf(file.path(loc, "DESCRIPTION"), fields = "Version")[1, 1]
    if (got != want) problems <- c(problems, sprintf("%s: found in %s, expected %s", p, got, want))
    if (version != expected$version[[i]]) {
        problems <- c(problems, sprintf("%s: version %s, lock says %s", p, version, expected$version[[i]]))
    }
}

t0 <- proc.time()[["elapsed"]]
for (p in expected$package) {
    err <- tryCatch({
        loadNamespace(p)
        NULL
    }, error = conditionMessage)
    if (!is.null(err)) problems <- c(problems, sprintf("%s: loadNamespace failed: %s", p, err))
}
load_s <- proc.time()[["elapsed"]] - t0

# R records namespace paths with symlinks resolved, i.e. inside the package store.
for (ns in setdiff(loadedNamespaces(), "base")) {
    path <- normalizePath(getNamespaceInfo(ns, "path"))
    linked <- file.path(env_lib, ns)
    ok <- (file.exists(linked) && normalizePath(linked) == path) || dirname(path) == r_lib
    if (!ok) problems <- c(problems, sprintf("%s loaded from %s", ns, path))
}

# A system R of the same minor version must not leak into the process through
# absolute install names (libR, libRblas, libgfortran, ...).
if (Sys.info()[["sysname"]] == "Darwin") {
    maps <- system(paste("/usr/sbin/lsof -p", Sys.getpid()), intern = TRUE)
    images <- sub(".* (/.*)$", "\\1", grep("[.](dylib|so)$|/exec/R$", maps, value = TRUE))
    home <- normalizePath(R.home())
    if (!startsWith(home, "/Library/Frameworks/R.framework")) {
        leaked <- images[startsWith(images, "/Library/Frameworks/R.framework")]
        problems <- c(problems, sprintf("image mapped from system R: %s", leaked))
    }
}

cat(sprintf("verify: %d packages checked, %d namespaces loaded in %.1fs, %d problems\n",
            nrow(expected), length(loadedNamespaces()), load_s, length(problems)))
if (length(problems)) {
    cat(problems, sep = "\n")
    quit(status = 1)
}
