#!/usr/bin/env Rscript
# gen_vcf2maf.R — Convert annotated somatic VCF (.vcf/.vcf.gz from nf-core/sarek,
# VEP CSQ, or SnpEff ANN) into GDC-compliant MAF TSV via VariantAnnotation, with
# optional 3-mer Context extraction from reference FASTA via Rsamtools::FaFile.

.find_common <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  fa <- sub("^--file=", "", args[startsWith(args, "--file=")])
  sd <- if (length(fa)) dirname(normalizePath(fa[[1L]])) else getwd()
  file.path(dirname(dirname(dirname(sd))), "lib", "_common.R")
}
source(.find_common())
require_pkg("VariantAnnotation")
require_pkg("GenomicRanges")

opts <- parse_cli(list(
  list(flag = "--vcf", dest = "vcf", type = "character", required = TRUE),
  list(flag = "--output_maf", dest = "output_maf", type = "character", required = TRUE),
  list(flag = "--tumor_sample", dest = "tumor_sample", type = "character", default = NULL),
  list(flag = "--normal_sample", dest = "normal_sample", type = "character", default = NULL),
  list(flag = "--include_filtered", dest = "include_filtered", type = "logical", default = FALSE),
  list(flag = "--pass_only", dest = "pass_only", type = "logical", default = TRUE),
  list(flag = "--ref_fasta", dest = "ref_fasta", type = "character", default = NULL),
  list(flag = "--ncbi_build", dest = "ncbi_build", type = "character", default = "GRCh38"),
  list(flag = "--allow_large_vcf", dest = "allow_large_vcf", type = "logical", default = FALSE)
), description = "Convert annotated somatic VCF to GDC MAF with optional FASTA 3-mer Context")

if (!file.exists(opts$vcf)) fail(paste0("VCF file not found: ", opts$vcf))
vcf_mb <- round(file.info(opts$vcf)$size / (1024^2), 1)
if (is.finite(vcf_mb) && vcf_mb > 150 && !isTRUE(opts$allow_large_vcf)) {
  fail(paste0("VCF file size (", vcf_mb, " MB) exceeds local-host safety limit (150 MB). ",
              "Pre-filter somatic PASS variants via nf-core/workflows/sarek or bcftools first, or pass --allow_large_vcf true on a high-RAM workstation."))
}
vcf <- VariantAnnotation::readVcf(opts$vcf, genome = opts$ncbi_build)

# Filter PASS / '.' unless include_filtered=true
if (!opts$include_filtered && opts$pass_only) {
  flt <- as.character(SummarizedExperiment::rowRanges(vcf)$FILTER)
  keep <- is.na(flt) | flt %in% c("PASS", ".")
  vcf <- vcf[keep]
}
if (nrow(vcf) == 0L) fail("Zero variants remaining after FILTER step.")

rr <- SummarizedExperiment::rowRanges(vcf)
chrom <- as.character(GenomicRanges::seqnames(rr))
start_pos <- as.integer(GenomicRanges::start(rr))
end_pos <- as.integer(GenomicRanges::end(rr))
ref <- as.character(VariantAnnotation::ref(vcf))
alt <- vapply(VariantAnnotation::alt(vcf), function(x) as.character(x[[1L]]), character(1L))

vtype <- ifelse(nchar(ref) == 1L & nchar(alt) == 1L, "SNP",
         ifelse(nchar(ref) > nchar(alt), "DEL",
         ifelse(nchar(ref) < nchar(alt), "INS", "DNP")))

# Map VEP/SnpEff consequence to GDC Variant_Classification
map_consequence <- function(csq_str) {
  s <- tolower(csq_str)
  if (grepl("frameshift", s)) return("Frame_Shift_Del")
  if (grepl("stop_gained|nonsense", s)) return("Nonsense_Mutation")
  if (grepl("splice_acceptor|splice_donor|splice_site", s)) return("Splice_Site")
  if (grepl("missense", s)) return("Missense_Mutation")
  if (grepl("inframe_deletion", s)) return("In_Frame_Del")
  if (grepl("inframe_insertion", s)) return("In_Frame_Ins")
  if (grepl("start_lost", s)) return("Translation_Start_Site")
  if (grepl("stop_lost", s)) return("Nonstop_Mutation")
  if (grepl("synonymous", s)) return("Silent")
  if (grepl("intron", s)) return("Intron")
  if (grepl("5_prime_utr", s)) return("5'UTR")
  if (grepl("3_prime_utr", s)) return("3'UTR")
  "IGR"
}

info_df <- VariantAnnotation::info(vcf)
n_var <- nrow(vcf)
hugo <- rep("Unknown", n_var)
vclass <- rep("IGR", n_var)

if ("CSQ" %in% colnames(info_df)) {
  hdr <- VariantAnnotation::info(VariantAnnotation::header(vcf))["CSQ", "Description"]
  fields <- trimws(strsplit(sub("^.*Format:\\s*", "", hdr), "|", fixed = TRUE)[[1L]])
  sym_i <- which(fields %in% c("SYMBOL", "Gene"))[1L]
  csq_i <- which(fields == "Consequence")[1L]
  csq_list <- info_df$CSQ
  for (i in seq_len(n_var)) {
    recs <- as.character(csq_list[[i]])
    if (length(recs) > 0L) {
      parts <- strsplit(recs[[1L]], "|", fixed = TRUE)[[1L]]
      if (!is.na(sym_i) && sym_i <= length(parts) && nzchar(parts[[sym_i]])) hugo[[i]] <- parts[[sym_i]]
      if (!is.na(csq_i) && csq_i <= length(parts)) vclass[[i]] <- map_consequence(parts[[csq_i]])
    }
  }
} else if ("ANN" %in% colnames(info_df)) {
  ann_list <- info_df$ANN
  for (i in seq_len(n_var)) {
    recs <- as.character(ann_list[[i]])
    if (length(recs) > 0L) {
      parts <- strsplit(recs[[1L]], "|", fixed = TRUE)[[1L]]
      if (length(parts) >= 4L && nzchar(parts[[4L]])) hugo[[i]] <- parts[[4L]]
      if (length(parts) >= 2L) vclass[[i]] <- map_consequence(parts[[2L]])
    }
  }
}

# Tumor sample counts & VAF
samps <- colnames(vcf)
t_samp <- if (!is.null(opts$tumor_sample) && opts$tumor_sample %in% samps) opts$tumor_sample else if (length(samps) > 0L) samps[[1L]] else "TUMOR"
t_ref <- rep(NA_integer_, n_var); t_alt <- rep(NA_integer_, n_var); t_dep <- rep(NA_integer_, n_var); t_vaf <- rep(NA_real_, n_var)
geno <- VariantAnnotation::geno(vcf)
if (length(samps) > 0L && t_samp %in% samps) {
  if ("AD" %in% names(geno)) {
    ad <- geno$AD[, t_samp]
    t_ref <- vapply(ad, function(x) if (length(x) >= 1L) as.integer(x[[1L]]) else NA_integer_, integer(1L))
    t_alt <- vapply(ad, function(x) if (length(x) >= 2L) as.integer(x[[2L]]) else NA_integer_, integer(1L))
    t_dep <- t_ref + t_alt
  }
  if ("DP" %in% names(geno)) {
    dp <- as.integer(geno$DP[, t_samp])
    t_dep <- ifelse(is.na(t_dep), dp, t_dep)
  }
  if ("AF" %in% names(geno)) {
    af <- vapply(geno$AF[, t_samp], function(x) if (length(x) >= 1L) as.numeric(x[[1L]]) else NA_real_, numeric(1L))
    t_vaf <- af
  }
  t_vaf <- ifelse(is.na(t_vaf) & is.finite(t_dep) & t_dep > 0, t_alt / t_dep, t_vaf)
}

# Optional 3-mer Context extraction via Rsamtools::FaFile
ctx <- rep(NA_character_, n_var)
if (!is.null(opts$ref_fasta) && nzchar(opts$ref_fasta) && file.exists(opts$ref_fasta)) {
  require_pkg("Rsamtools")
  fa <- Rsamtools::FaFile(opts$ref_fasta)
  if (!file.exists(paste0(opts$ref_fasta, ".fai"))) Rsamtools::indexFa(opts$ref_fasta)
  snp_i <- which(vtype == "SNP" & start_pos > 1L)
  if (length(snp_i) > 0L) {
    gr_ctx <- GenomicRanges::GRanges(seqnames = chrom[snp_i], ranges = IRanges::IRanges(start = start_pos[snp_i] - 1L, end = start_pos[snp_i] + 1L))
    seqs <- tryCatch(as.character(Rsamtools::getSeq(fa, gr_ctx)), error = function(e) rep(NA_character_, length(snp_i)))
    ctx[snp_i] <- toupper(seqs)
  }
}

maf_df <- data.frame(
  Hugo_Symbol = hugo,
  NCBI_Build = opts$ncbi_build,
  Chromosome = chrom,
  Start_Position = start_pos,
  End_Position = end_pos,
  Strand = "+",
  Variant_Classification = vclass,
  Variant_Type = vtype,
  Reference_Allele = ref,
  Tumor_Seq_Allele2 = alt,
  Tumor_Sample_Barcode = t_samp,
  t_depth = t_dep,
  t_ref_count = t_ref,
  t_alt_count = t_alt,
  t_vaf = round(t_vaf, 5),
  Context = ctx,
  stringsAsFactors = FALSE
)

write_tsv(maf_df, opts$output_maf)
art <- write_artifact(opts$output_maf, "gen_vcf2maf", "Converted Somatic GDC MAF", inputs = opts$vcf,
                      shape = list(rows = nrow(maf_df), cols = ncol(maf_df)))

emit(list(
  vcf = normalizePath(opts$vcf, mustWork = FALSE),
  output_maf = normalizePath(opts$output_maf, mustWork = FALSE),
  tumor_sample = t_samp,
  n_variants = nrow(maf_df),
  n_snps = sum(vtype == "SNP"),
  has_trinucleotide_context = any(!is.na(ctx)),
  artifacts = list(art)
))
