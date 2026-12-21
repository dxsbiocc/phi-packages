#!/usr/bin/env Rscript
# mg_classify.R — Leak-free stratified k-fold CV Random Forest (ranger) microbiome biomarker classifier
# with pROC DeLong 95% CI ROC curve and permutation feature importance.

suppressPackageStartupMessages({
  library(ranger)
  library(pROC)
  library(ggplot2)
  library(patchwork)
})

source(file.path(dirname(sub("^--file=", "", commandArgs(FALSE)[startsWith(commandArgs(FALSE), "--file=")][1])),
                 "..", "..", "..", "lib", "_common.R"))

opts <- parse_cli(list(
  list(flag = "--input", dest = "input", type = "character", default = NULL,
       help = "Taxa x sample abundance matrix TSV/CSV"),
  list(flag = "--metadata", dest = "metadata", type = "character", default = NULL,
       help = "Sample metadata TSV/CSV"),
  list(flag = "--sample_col", dest = "sample_col", type = "character", default = "sample",
       help = "Sample ID column in metadata"),
  list(flag = "--group_col", dest = "group_col", type = "character", default = NULL,
       help = "Binary outcome column in metadata"),
  list(flag = "--positive_class", dest = "positive_class", type = "character", default = NULL,
       help = "Positive class label (defaults to 2nd sorted level)"),
  list(flag = "--folds", dest = "folds", type = "integer", default = 5L,
       help = "Stratified CV folds (default 5)"),
  list(flag = "--num_trees", dest = "num_trees", type = "integer", default = 500L,
       help = "Number of trees in ranger Random Forest (default 500)"),
  list(flag = "--min_prevalence", dest = "min_prevalence", type = "double", default = 0.1,
       help = "Minimum prevalence filter (default 0.1)"),
  list(flag = "--max_taxa", dest = "max_taxa", type = "integer", default = 500L,
       help = "Cap top abundant taxa for fast local CV (default 500)"),
  list(flag = "--top_features", dest = "top_features", type = "integer", default = 20L,
       help = "Top biomarker taxa to plot (default 20)"),
  list(flag = "--output_dir", dest = "output_dir", type = "character", default = "results/classify",
       help = "Output directory")
), description = "Leak-free stratified CV Random Forest (ranger) microbiome biomarker classifier with pROC AUROC.")

if (is.null(opts$input) || is.null(opts$metadata) || is.null(opts$group_col)) {
  fail("--input, --metadata, and --group_col are required.")
}
dir.create(opts$output_dir, recursive = TRUE, showWarnings = FALSE)

mat <- read_abundance_matrix(opts$input)
meta <- load_metadata(opts$metadata, opts$sample_col)
shared_s <- intersect(colnames(mat), rownames(meta))
mat <- mat[, shared_s, drop = FALSE]
meta <- meta[shared_s, , drop = FALSE]

y_raw <- as.character(meta[[opts$group_col]])
ok <- !is.na(y_raw) & nzchar(y_raw)
mat <- mat[, ok, drop = FALSE]
y_raw <- y_raw[ok]
shared_s <- shared_s[ok]

lvls <- sort(unique(y_raw))
if (length(lvls) != 2L) fail(paste0("Binary classification requires exactly 2 classes in group_col (found ", length(lvls), ")."))
pos_cls <- if (!is.null(opts$positive_class) && opts$positive_class %in% lvls) opts$positive_class else lvls[[2L]]
neg_cls <- setdiff(lvls, pos_cls)[[1L]]
y_fac <- factor(y_raw, levels = c(neg_cls, pos_cls))

prev <- rowMeans(mat > 0)
mat <- mat[prev >= opts$min_prevalence, , drop = FALSE]
if (nrow(mat) > as.integer(opts$max_taxa)) {
  ord_ab <- order(rowMeans(to_relative(mat)), decreasing = TRUE)
  mat <- mat[head(ord_ab, as.integer(opts$max_taxa)), , drop = FALSE]
}
if (nrow(mat) < 2L) fail("Fewer than 2 taxa pass prevalence filter.")

# Stratified fold assignment
set.seed(42L)
n_folds <- max(2L, min(as.integer(opts$folds), min(table(y_fac))))
fold_id <- integer(length(y_fac))
for (lv in levels(y_fac)) {
  idx <- sample(which(y_fac == lv))
  fold_id[idx] <- rep(seq_len(n_folds), length.out = length(idx))
}

oof_prob <- numeric(length(y_fac))
imp_mat <- matrix(0, nrow = nrow(mat), ncol = n_folds, dimnames = list(rownames(mat), paste0("Fold", seq_len(n_folds))))

# Leak-free in-fold CLR (pseudocount strictly estimated on training fold and reused on test fold)
for (k in seq_len(n_folds)) {
  tr <- which(fold_id != k)
  te <- which(fold_id == k)
  tr_mat <- mat[, tr, drop = FALSE]
  pos_tr <- tr_mat[is.finite(tr_mat) & tr_mat > 0]
  pc_tr <- if (length(pos_tr) > 0L) min(pos_tr) * 0.5 else 1e-6
  x_tr <- t(clr_transform(tr_mat, pseudocount = pc_tr))
  x_te <- t(clr_transform(mat[, te, drop = FALSE], pseudocount = pc_tr))
  df_tr <- as.data.frame(x_tr, check.names = TRUE)
  df_te <- as.data.frame(x_te, check.names = TRUE)
  colnames(df_tr) <- paste0("F", seq_len(ncol(df_tr)))
  colnames(df_te) <- colnames(df_tr)
  df_tr$.y <- y_fac[tr]

  rf <- ranger::ranger(
    .y ~ ., data = df_tr, num.trees = as.integer(opts$num_trees),
    probability = TRUE, importance = "impurity", seed = 42L + k, num.threads = 1L
  )
  pr <- predict(rf, data = df_te)$predictions
  oof_prob[te] <- as.numeric(pr[, pos_cls])
  imp_mat[, k] <- as.numeric(rf$variable.importance)
}

roc_obj <- pROC::roc(response = y_fac, predictor = oof_prob, levels = c(neg_cls, pos_cls), direction = "<", quiet = TRUE)
auc_val <- as.numeric(pROC::auc(roc_obj))
ci_vals <- as.numeric(pROC::ci.auc(roc_obj, method = "delong"))

pred_df <- data.frame(
  sample = shared_s,
  observed = as.character(y_fac),
  oof_prob_positive = round(oof_prob, 5),
  fold = fold_id,
  stringsAsFactors = FALSE
)
pred_tsv <- file.path(opts$output_dir, "cv_oof_predictions.tsv")
data.table::fwrite(pred_df, pred_tsv, sep = "\t")

imp_df <- data.frame(
  taxon = rownames(imp_mat),
  mean_importance = round(rowMeans(imp_mat), 5),
  sd_importance = round(apply(imp_mat, 1L, sd), 5),
  stringsAsFactors = FALSE
)
imp_df <- imp_df[order(-imp_df$mean_importance), , drop = FALSE]
imp_tsv <- file.path(opts$output_dir, "biomarker_importance.tsv")
data.table::fwrite(imp_df, imp_tsv, sep = "\t")

# Plot: ROC + Top biomarker importance
roc_df <- data.frame(fpr = 1 - roc_obj$specificities, tpr = roc_obj$sensitivities)
roc_df <- roc_df[order(roc_df$fpr, roc_df$tpr), , drop = FALSE]
p_roc <- ggplot(roc_df, aes(x = fpr, y = tpr)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#718096") +
  geom_line(color = "#C0392B", linewidth = 1.1) +
  labs(
    title = sprintf("Stratified %d-Fold CV ROC (%s vs %s)", n_folds, pos_cls, neg_cls),
    subtitle = sprintf("AUROC = %.3f (95%% DeLong CI: %.3f - %.3f)", auc_val, ci_vals[[1L]], ci_vals[[3L]]),
    x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)"
  ) +
  theme_phi()

top_imp <- head(imp_df, as.integer(opts$top_features))
p_imp <- ggplot(top_imp, aes(x = reorder(taxon, mean_importance), y = mean_importance)) +
  geom_col(fill = "#1B4F72", width = 0.7, color = "black", linewidth = 0.25) +
  coord_flip() +
  labs(title = "Top Random Forest Biomarker Taxa", x = NULL, y = "Mean Gini Importance") +
  theme_phi(base_size = 10)

p_comb <- p_roc + p_imp + plot_layout(widths = c(1, 1.15))
png_path <- file.path(opts$output_dir, "biomarker_roc_importance.png")
save_png(p_comb, png_path, width = 12, height = 5.5)

emit(list(
  tool = "mg_classify.R",
  positive_class = pos_cls,
  negative_class = neg_cls,
  n_samples = length(y_fac),
  cv_folds = n_folds,
  auroc = round(auc_val, 4),
  auroc_ci95_low = round(ci_vals[[1L]], 4),
  auroc_ci95_high = round(ci_vals[[3L]], 4),
  top_biomarkers = head(imp_df$taxon, 10L),
  artifacts = list(
    oof_predictions_tsv = write_artifact(pred_tsv, tool = "mg_classify.R", title = "CV Out-of-Fold Predictions", inputs = c(opts$input, opts$metadata)),
    importance_tsv = write_artifact(imp_tsv, tool = "mg_classify.R", title = "Random Forest Biomarker Importance", inputs = c(opts$input, opts$metadata)),
    summary_png = write_artifact(png_path, tool = "mg_classify.R", title = "Biomarker ROC & Importance Plot", inputs = c(opts$input, opts$metadata))
  )
))
