#!/usr/bin/env Rscript
# mg_inspect.R — Inspect a directory of metagenomic/microbiome files (TaxPasta, Kraken2, Bracken,
# MetaPhlAn, HUMAnN, ASV tables, Newick trees, QUAST, CheckM2, GTDB-Tk) and suggest route.

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input_dir", dest = "input_dir", type = "character", default = ".",
       help = "Directory to scan recursively for microbiome/metagenomics inputs"),
  list(flag = "--max_depth", dest = "max_depth", type = "integer", default = 3L,
       help = "Maximum directory scan depth (default 3)")
), description = "Inspect metagenomics project directory and triage profiling vs amplicon vs MAG routes.")

if (!dir.exists(opts$input_dir)) fail(paste0("Directory not found: ", opts$input_dir))

all_files <- list.files(opts$input_dir, recursive = TRUE, full.names = TRUE)
base_norm <- sub("/+$", "", normalizePath(opts$input_dir, winslash = "/", mustWork = FALSE))
all_norm <- normalizePath(all_files, winslash = "/", mustWork = FALSE)
prefix <- paste0(base_norm, "/")
rel_paths <- ifelse(startsWith(all_norm, prefix), substr(all_norm, nchar(prefix) + 1L, nchar(all_norm)), basename(all_norm))
depths <- lengths(regmatches(rel_paths, gregexpr("/", rel_paths))) + 1L
files <- all_files[depths <= opts$max_depth]
rel_paths <- rel_paths[depths <= opts$max_depth]
bn <- basename(files)

in_taxpasta_dir <- grepl("(^|/)taxpasta(/|$)", base_norm, ignore.case = TRUE)
tabular_mask <- grepl("\\.(tsv|csv)$", bn, ignore.case = TRUE)
header_taxpasta <- logical(length(files))
if (any(tabular_mask)) {
  header_taxpasta[tabular_mask] <- vapply(files[tabular_mask], is_taxpasta_header_file, logical(1L))
}
is_taxpasta <- tabular_mask & (
  in_taxpasta_dir |
  grepl("(^|/)taxpasta/", rel_paths, ignore.case = TRUE) |
  grepl("taxpasta.*\\.(tsv|csv)$", bn, ignore.case = TRUE) |
  header_taxpasta
)

detected <- list(
  fastq = files[grepl("\\.(fastq|fq)(\\.gz)?$", bn, ignore.case = TRUE)],
  taxpasta = files[is_taxpasta],
  kraken_bracken = files[!is_taxpasta & grepl("(kraken|bracken|kreport).*\\.(txt|tsv|report)$", bn, ignore.case = TRUE)],
  metaphlan = files[!is_taxpasta & grepl("(metaphlan|mpa|profile).*\\.(txt|tsv)$", bn, ignore.case = TRUE)],
  humann = files[grepl("(pathabundance|genefamilies|pathcoverage|humann).*\\.(tsv|txt)$", bn, ignore.case = TRUE)],
  asv_or_matrix = files[!is_taxpasta & grepl("(asv|otu|feature|abundance|counts|taxa).*\\.(tsv|csv)$", bn, ignore.case = TRUE)],
  trees = files[grepl("\\.(nwk|newick|tre|tree)$", bn, ignore.case = TRUE)],
  quast = files[grepl("report\\.tsv$", bn, ignore.case = TRUE) & grepl("quast", files, ignore.case = TRUE)],
  checkm = files[grepl("(quality_report|checkm).*\\.(tsv|txt)$", bn, ignore.case = TRUE)],
  gtdbtk = files[grepl("gtdbtk\\..*summary\\.tsv$", bn, ignore.case = TRUE)],
  mag_fastas = files[grepl("\\.(fa|fna|fasta)(\\.gz)?$", bn, ignore.case = TRUE) & grepl("(bin|mag|genome)", files, ignore.case = TRUE)]
)

routes <- character(0)
if (length(detected$fastq) > 0L) routes <- c(routes, "upstream_wrappers (nf-core/workflows/taxprofiler, nf-core/workflows/ampliseq, nf-core/workflows/mag, local/modules/kneaddata)")
if (length(detected$taxpasta) + length(detected$kraken_bracken) + length(detected$metaphlan) + length(detected$humann) + length(detected$asv_or_matrix) > 0L) {
  routes <- c(routes, "metagenomics-profiling")
}
if (length(detected$trees) > 0L && length(detected$asv_or_matrix) > 0L) routes <- c(routes, "metagenomics-amplicon")
if (length(detected$checkm) + length(detected$gtdbtk) + length(detected$quast) + length(detected$mag_fastas) > 0L) {
  routes <- c(routes, "metagenomics-mag")
}

counts <- lapply(detected, length)
previews <- lapply(detected, function(x) head(x, 10L))

emit(list(
  tool = "mg_inspect.R",
  input_dir = opts$input_dir,
  n_files_scanned = length(files),
  detected_counts = counts,
  detected_previews = previews,
  recommended_routes = as.list(routes)
))
