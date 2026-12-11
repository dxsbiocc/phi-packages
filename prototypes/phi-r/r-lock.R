#!/usr/bin/env Rscript
# phi-r resolver: r.yaml -> r.lock.json. Runs in CI on the exact target R version,
# because base and recommended package versions are read from that R.
#
# Usage: Rscript r-lock.R <spec.yaml> <r.lock.json> <artifact-dir>

suppressPackageStartupMessages({
    library(yaml)
    library(jsonlite)
    library(digest)
})

args <- commandArgs(TRUE)
if (length(args) != 3) stop("usage: Rscript r-lock.R <spec.yaml> <r.lock.json> <artifact-dir>")
spec <- read_yaml(args[[1]])
lock_path <- args[[2]]
artifacts <- args[[3]]
dir.create(file.path(artifacts, "sha256"), recursive = TRUE, showWarnings = FALSE)
options(timeout = 900)
started <- Sys.time()

if (!identical(as.character(getRversion()), spec$r)) {
    stop(sprintf("run the resolver on R %s (this is R %s)", spec$r, getRversion()))
}
r_minor <- sub("^(\\d+\\.\\d+).*", "\\1", spec$r)
platforms <- list(
    "darwin-arm64" = list(contrib = sprintf("bin/macosx/big-sur-arm64/contrib/%s", r_minor),
                          ext = "tgz", os = "unix", built = "aarch64-apple-darwin",
                          runtime = list(kind = "macos-pkg",
                                         path = sprintf("bin/macosx/big-sur-arm64/base/R-%s-arm64.pkg", spec$r),
                                         rHome = sprintf("R.framework/Versions/%s-arm64/Resources", r_minor))),
    "win-x64" = list(contrib = sprintf("bin/windows/contrib/%s", r_minor),
                     ext = "zip", os = "windows", built = "mingw32",
                     runtime = list(kind = "inno",
                                    path = sprintf("bin/windows/base/old/%s/R-%s-win.exe", spec$r, spec$r),
                                    rHome = "."))
)
repos <- lapply(spec$repos, function(r) list(url = r$url, mirrors = I(unlist(r$mirrors))))
repos$github <- list(url = "https://codeload.github.com", mirrors = I(character()))
base_pkgs <- rownames(installed.packages(lib.loc = .Library, priority = "base"))
bundled <- installed.packages(lib.loc = .Library, priority = "recommended")[, "Version"]

fetch_urls <- function(id, path) paste(c(unlist(repos[[id]]$mirrors), repos[[id]]$url), path, sep = "/")

# ---- content-addressed artifact store ---------------------------------------

known_path <- file.path(artifacts, "known.json")
known <- if (file.exists(known_path)) fromJSON(known_path, simplifyVector = FALSE) else list()

fetch_all <- function(items, required = TRUE) {
    # items: list of list(id, path, md5 = NA, sha256 = NA); returns sha256 per item,
    # NA for items that could not be downloaded when required = FALSE.
    keys <- vapply(items, function(x) paste(repos[[x$id]]$url, x$path, sep = "/"), "")
    todo <- which(vapply(seq_along(items), function(i) {
        sha <- known[[keys[i]]]
        is.null(sha) || !file.exists(file.path(artifacts, "sha256", sha))
    }, TRUE))
    for (attempt in 1:3) {
        if (!length(todo)) break
        for (chunk in split(todo, ceiling(seq_along(todo) / 24))) {
            urls <- vapply(chunk, function(i) {
                u <- fetch_urls(items[[i]]$id, items[[i]]$path)
                u[[min(attempt, length(u))]]
            }, "")
            dest <- file.path(artifacts, sprintf("part-%d", chunk))
            try(suppressWarnings(download.file(urls, dest, method = "libcurl", quiet = TRUE, mode = "wb")), silent = TRUE)
            for (j in seq_along(chunk)) {
                i <- chunk[[j]]
                if (!file.exists(dest[j]) || file.size(dest[j]) == 0) next
                md5 <- items[[i]]$md5
                if (!is.null(md5) && !is.na(md5) && tools::md5sum(dest[j])[[1]] != md5) {
                    unlink(dest[j])
                    next
                }
                sha <- digest(file = dest[j], algo = "sha256")
                file.rename(dest[j], file.path(artifacts, "sha256", sha))
                known[[keys[i]]] <<- sha
            }
        }
        todo <- todo[vapply(todo, function(i) is.null(known[[keys[i]]]), TRUE)]
        writeLines(toJSON(known[order(names(known))], auto_unbox = TRUE, pretty = TRUE), known_path)
    }
    if (length(todo) && required) stop("download failed: ", paste(keys[todo], collapse = ", "))
    shas <- vapply(keys, function(k) if (is.null(known[[k]])) NA_character_ else known[[k]], "")
    for (i in seq_along(items)) {
        want <- items[[i]]$sha256
        if (!is.null(want) && !is.na(want) && !is.na(shas[[i]]) && shas[[i]] != want) {
            stop(sprintf("%s: sha256 %s, spec pins %s", keys[i], shas[[i]], want))
        }
    }
    unname(shas)
}

# ---- dependency metadata -----------------------------------------------------

split_deps <- function(row, fields) {
    out <- list()
    for (f in fields) {
        v <- row[[f]]
        if (!is.null(v) && !is.na(v)) out <- c(out, unname(tools:::.split_dependencies(v)))
    }
    out
}
satisfies <- function(have, d) {
    is.null(d$op) || do.call(d$op, list(package_version(have), package_version(d$version)))
}
r_ok <- function(depends) {
    all(vapply(split_deps(list(Depends = depends), "Depends"), function(d) {
        d$name != "R" || satisfies(spec$r, d)
    }, TRUE))
}

index_cols <- c("Package", "Version", "Depends", "Imports", "LinkingTo", "NeedsCompilation", "OS_type", "MD5sum")
read_index <- function(id, contrib, kind) {
    url <- paste(fetch_urls(id, contrib)[[1]], sep = "/")
    db <- available.packages(contriburl = url, filters = list())
    df <- as.data.frame(db[, index_cols, drop = FALSE], stringsAsFactors = FALSE)
    df$repo <- rep(id, nrow(df))
    df$contrib <- rep(contrib, nrow(df))
    df$kind <- rep(kind, nrow(df))
    df
}

# Binary first (Windows/macOS never compile); otherwise a source package without
# compiled code. Highest version wins, ties go to the earlier repo (bioc, cran).
pick <- function(cands) {
    pool <- cands[cands$kind == "binary", , drop = FALSE]
    if (!nrow(pool)) pool <- cands[cands$kind == "source" & cands$NeedsCompilation %in% "no", , drop = FALSE]
    if (!nrow(pool)) return(NULL)
    v <- package_version(pool$Version)
    pool[which(v == max(v))[1], , drop = FALSE]
}

# ---- pinned sources: GitHub refs and CRAN Archive versions ---------------------
# Same tarball on every platform; they override index candidates of the same name.

pinned_items <- c(
    lapply(spec$github, function(g) list(name = g$name, id = "github", path = sprintf("%s/tar.gz/%s", g$repo, g$ref), sha256 = g$sha256)),
    lapply(spec$archived, function(a) list(name = a$name, id = "cran", path = sprintf("src/contrib/Archive/%s/%s_%s.tar.gz", a$name, a$name, a$version)))
)
pinned <- list()
if (length(pinned_items)) {
    shas <- fetch_all(pinned_items)
    for (i in seq_along(pinned_items)) {
        it <- pinned_items[[i]]
        tarball <- file.path(artifacts, "sha256", shas[[i]])
        listing <- untar(tarball, list = TRUE)
        top <- sub("/.*", "", listing[[1]])
        if (any(startsWith(listing, paste0(top, "/src/")))) {
            stop(it$name, " has compiled code: build it into the gap repository")
        }
        tmp <- tempfile()
        untar(tarball, files = paste0(top, "/DESCRIPTION"), exdir = tmp)
        d <- as.data.frame(read.dcf(file.path(tmp, top, "DESCRIPTION")), stringsAsFactors = FALSE)
        if (d$Package != it$name) stop(sprintf("%s: DESCRIPTION says %s", it$name, d$Package))
        for (f in setdiff(index_cols, names(d))) d[[f]] <- NA_character_
        row <- d[, index_cols, drop = FALSE]
        row$NeedsCompilation <- "no"
        row$repo <- it$id
        row$contrib <- NA_character_
        row$kind <- "source"
        row$path <- it$path
        row$sha256 <- shas[[i]]
        if (!r_ok(row$Depends)) stop(it$name, " requires a newer R")
        pinned[[it$name]] <- row
    }
}

# ---- resolve one platform ------------------------------------------------------

resolve <- function(pname) {
    p <- platforms[[pname]]
    idx <- rbind(
        read_index("bioc", p$contrib, "binary"), read_index("cran", p$contrib, "binary"),
        read_index("bioc", "src/contrib", "source"), read_index("cran", "src/contrib", "source")
    )
    idx <- idx[vapply(idx$Depends, r_ok, TRUE) & (is.na(idx$OS_type) | idx$OS_type == p$os), , drop = FALSE]
    by_name <- split(idx, idx$Package)

    chosen <- list()
    edges <- list()
    missing <- character()
    queue <- c(unlist(spec$packages), names(pinned))
    while (length(queue)) {
        n <- queue[[1]]
        queue <- queue[-1]
        if (n %in% base_pkgs || n %in% names(chosen) || n %in% missing) next
        row <- if (!is.null(pinned[[n]])) pinned[[n]] else if (!is.null(by_name[[n]])) pick(by_name[[n]])
        if (is.null(row)) {
            missing <- c(missing, n)
            next
        }
        chosen[[n]] <- row
        # LinkingTo is compile-time only: a binary package already contains what it linked.
        fields <- if (row$kind == "binary") c("Depends", "Imports") else c("Depends", "Imports", "LinkingTo")
        for (d in split_deps(row, fields)) {
            if (d$name == "R" || d$name %in% base_pkgs) next
            edges[[length(edges) + 1]] <- list(from = n, from_version = row$Version, d = d)
            queue <- c(queue, d$name)
        }
    }
    if (length(missing)) stop(pname, ": no binary or pure-R source for ", paste(missing, collapse = ", "))

    # Recommended packages: use the copy bundled with R unless a constraint needs newer.
    provided <- list()
    for (n in intersect(names(chosen), names(bundled))) {
        on_n <- Filter(function(e) e$d$name == n, edges)
        if (all(vapply(on_n, function(e) satisfies(bundled[[n]], e$d), TRUE))) {
            provided[[n]] <- unname(bundled[[n]])
            chosen[[n]] <- NULL
        }
    }

    violations <- character()
    for (e in edges) {
        n <- e$d$name
        have <- if (!is.null(provided[[n]])) provided[[n]] else chosen[[n]]$Version
        if (!satisfies(have, e$d)) {
            violations <- c(violations, sprintf("%s %s -> %s (%s %s), resolved %s",
                e$from, e$from_version, n, e$d$op, e$d$version, have))
        }
    }
    if (length(violations)) stop(pname, ": version conflicts\n  ", paste(unique(violations), collapse = "\n  "))

    # Artifacts: download once, verify the index MD5, address by sha256.
    repo_rows <- Filter(function(r) is.null(pinned[[r$Package]]), chosen)
    items <- lapply(repo_rows, function(r) {
        ext <- if (r$kind == "binary") p$ext else "tar.gz"
        list(id = r$repo, path = sprintf("%s/%s_%s.%s", r$contrib, r$Package, r$Version, ext), md5 = r$MD5sum)
    })
    shas <- fetch_all(unname(items), required = FALSE)
    names(shas) <- names(repo_rows)

    # Indexes can list binaries that are already deleted (archived packages). Fall back
    # to the same version's source, only if it has no compiled code.
    for (n in names(shas)[is.na(shas)]) {
        r <- chosen[[n]]
        if (r$kind != "binary") stop(pname, ": cannot download ", items[[n]]$path)
        tarball <- sprintf("%s_%s.tar.gz", n, r$Version)
        alts <- list(list(id = r$repo, path = file.path("src/contrib", tarball)),
                     list(id = r$repo, path = file.path("src/contrib/Archive", n, tarball)))
        sha <- NA_character_
        for (alt in alts) {
            sha <- fetch_all(list(alt), required = FALSE)
            if (!is.na(sha)) break
        }
        if (is.na(sha)) stop(pname, ": ", n, " ", r$Version, " has neither a binary nor a source artifact")
        listing <- untar(file.path(artifacts, "sha256", sha), list = TRUE)
        if (any(grepl("^[^/]+/src/", listing))) stop(pname, ": ", n, " binary is gone and the source needs compilation")
        message(sprintf("%s: %s binary is listed but deleted upstream; using %s", pname, n, alt$path))
        chosen[[n]]$kind <- "source"
        items[[n]]$path <- alt$path
        shas[[n]] <- sha
    }

    packages <- list()
    for (n in sort(names(chosen))) {
        r <- chosen[[n]]
        deps <- unique(vapply(split_deps(r, c("Depends", "Imports", if (r$kind == "source") "LinkingTo")), `[[`, "", "name"))
        entry <- list(
            version = r$Version,
            kind = r$kind,
            repo = r$repo,
            path = if (!is.null(pinned[[n]])) r$path else items[[n]]$path,
            sha256 = if (!is.null(pinned[[n]])) r$sha256 else shas[[n]],
            needsCompilation = identical(r$NeedsCompilation, "yes"),
            depends = I(sort(intersect(deps, names(chosen))))
        )
        if (r$kind == "binary") {
            f <- file.path(artifacts, "sha256", entry$sha256)
            tmp <- tempfile()
            member <- paste0(n, "/DESCRIPTION")
            listing <- if (p$ext == "zip") unzip(f, list = TRUE)$Name else untar(f, list = TRUE)
            if (p$ext == "zip") unzip(f, files = member, exdir = tmp) else untar(f, files = member, exdir = tmp)
            built <- read.dcf(file.path(tmp, member), fields = "Built")[1, 1]
            parts <- trimws(strsplit(built, ";")[[1]])
            # Compiled code is whatever ships in libs/ (Windows indexes have no
            # NeedsCompilation field). Pure-R binaries record no platform.
            entry$needsCompilation <- any(startsWith(listing, paste0(n, "/libs/")))
            platform_ok <- grepl(p$built, parts[[2]], fixed = TRUE) || (!entry$needsCompilation && parts[[2]] == "")
            if (!startsWith(parts[[1]], paste0("R ", r_minor, ".")) || !platform_ok) {
                stop(sprintf("%s %s: built for %s, need R %s on %s", pname, n, built, r_minor, p$built))
            }
            entry$built <- sub("^R ", "", parts[[1]])
        }
        packages[[n]] <- entry
    }
    cat(sprintf("%-13s closure %d: %d binary (%d compiled), %d source, %d provided by R\n",
        pname, length(packages) + length(provided),
        sum(vapply(packages, function(x) x$kind == "binary", TRUE)),
        sum(vapply(packages, function(x) x$needsCompilation, TRUE)),
        sum(vapply(packages, function(x) x$kind == "source", TRUE)), length(provided)))
    list(provided = provided[order(names(provided))], packages = packages)
}

# The R runtime itself is pinned like any package: users never install R.
runtime <- function(pname) {
    rt <- platforms[[pname]]$runtime
    sha <- fetch_all(list(list(id = "cran", path = rt$path)))
    c(list(version = spec$r), rt[c("kind")], list(repo = "cran", path = rt$path, sha256 = sha), rt["rHome"])
}

lock <- list(
    lockVersion = 2,
    id = spec$id,
    r = spec$r,
    bioconductor = spec$bioconductor,
    repos = repos[order(names(repos))],
    platforms = setNames(lapply(spec$platforms, function(p) c(list(runtime = runtime(p)), resolve(p))), spec$platforms)
)
writeLines(toJSON(lock, auto_unbox = TRUE, pretty = TRUE, null = "null"), lock_path)
writeLines(toJSON(known[order(names(known))], auto_unbox = TRUE, pretty = TRUE), known_path)
cat(sprintf("wrote %s in %.1fs\n", lock_path, as.numeric(difftime(Sys.time(), started, units = "secs"))))
