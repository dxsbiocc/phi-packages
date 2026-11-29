# Replicate-level differential cell-type composition (propeller-style, Phipson et al. 2022).
# Experimental unit = biological replicate (sample_column), NOT single cells.
need("ggplot2")

.squeeze_var_r <- function(s2, df_res) {
  pos <- is.finite(s2) & (s2 > 1e-12)
  if (sum(pos) < 3L || df_res <= 0L) {
    return(list(var_mod = s2, d0 = 0, s0_sq = if (any(pos)) stats::median(s2[pos]) else 1e-6))
  }
  z <- log(s2[pos])
  e_var <- stats::var(z) - trigamma(0.5 * df_res)
  if (e_var <= 0.02) {
    s0_sq <- exp(mean(z) - digamma(0.5 * df_res) + log(0.5 * df_res))
    return(list(var_mod = rep(s0_sq, length(s2)), d0 = 1e6, s0_sq = s0_sq))
  }
  lo <- 0.05
  hi <- 500.0
  for (it in seq_len(50L)) {
    mid <- 0.5 * (lo + hi)
    if (trigamma(0.5 * mid) > e_var) lo <- mid else hi <- mid
  }
  d0 <- 0.5 * (lo + hi)
  s0_sq <- exp(mean(z) - (digamma(0.5 * df_res) - log(0.5 * df_res)) + (digamma(0.5 * d0) - log(0.5 * d0)))
  list(var_mod = (d0 * s0_sq + df_res * s2) / (d0 + df_res), d0 = d0, s0_sq = s0_sq)
}

meta <- obj[[]]
cl_col <- if (!is.null(cluster_column) && nzchar(cluster_column)) cluster_column else group_by
missing_cols <- setdiff(c(sample_column, group_column, cl_col), colnames(meta))
if (length(missing_cols) > 0L) {
  msg <- paste0("composition skipped: missing metadata column(s): ", paste(missing_cols, collapse = ", "))
  message(msg)
  analysis_notes <- c(analysis_notes, msg)
  comp_info <- list(skipped = msg, cluster_column = cl_col)
} else {
  sub <- data.frame(
    sample = as.character(meta[[sample_column]]),
    group = as.character(meta[[group_column]]),
    cluster = as.character(meta[[cl_col]]),
    stringsAsFactors = FALSE
  )
  keep_rows <- !is.na(sub$sample) & nzchar(sub$sample) & !is.na(sub$group) & nzchar(sub$group) & !is.na(sub$cluster) & nzchar(sub$cluster)
  sub <- sub[keep_rows, , drop = FALSE]
  sub$unit <- paste(sub$sample, sub$group, sep = "|")

  unit_counts <- table(sub$unit)
  keep_units <- names(unit_counts)[unit_counts >= max(1L, as.integer(min_cells))]
  sub <- sub[sub$unit %in% keep_units, , drop = FALSE]
  unit_group <- stats::setNames(sub$group[!duplicated(sub$unit)], sub$unit[!duplicated(sub$unit)])

  if (!is.null(comp_case) && nzchar(comp_case) && !is.null(comp_control) && nzchar(comp_control)) {
    levels_vec <- c(comp_control, comp_case)
    if (!all(levels_vec %in% unit_group)) {
      stop("comp_case/comp_control missing in ", group_column, call. = FALSE)
    }
    keep_units <- keep_units[unit_group[keep_units] %in% levels_vec]
    sub <- sub[sub$unit %in% keep_units, , drop = FALSE]
  } else {
    levels_vec <- sorted_levels(unique(unit_group[keep_units]))
  }

  rep_counts <- vapply(levels_vec, function(lv) sum(unit_group[keep_units] == lv), integer(1))
  names(rep_counts) <- levels_vec
  if (length(levels_vec) < 2L || min(rep_counts) < 2L) {
    msg <- paste0("composition requires >=2 biological replicates in >=2 conditions; observed: ",
                  paste(names(rep_counts), rep_counts, sep = "=", collapse = ", "))
    message(msg)
    analysis_notes <- c(analysis_notes, msg)
    comp_info <- list(skipped = msg, replicates_per_group = as.list(rep_counts))
  } else {
    clusters <- sorted_levels(sub$cluster)
    units_sorted <- keep_units[order(match(unit_group[keep_units], levels_vec), keep_units)]
    tab <- table(factor(sub$unit, levels = units_sorted), factor(sub$cluster, levels = clusters))
    cnt_mat <- unclass(tab)
    totals <- rowSums(cnt_mat)
    prop_mat <- cnt_mat / pmax(totals, 1)

    Y <- if (identical(comp_transform, "asin")) {
      asin(sqrt(pmin(pmax(prop_mat, 0), 1)))
    } else {
      log((cnt_mat + 0.5) / pmax(totals - cnt_mat + 0.5, 0.5))
    }

    u_grp <- unname(unit_group[units_sorted])
    df_res <- length(units_sorted) - length(levels_vec)
    k_grp <- length(levels_vec)
    grp_means <- matrix(0, nrow = k_grp, ncol = length(clusters))
    s2_vec <- numeric(length(clusters))
    for (ci in seq_along(clusters)) {
      ss_in <- 0
      for (gi in seq_along(levels_vec)) {
        mk <- u_grp == levels_vec[[gi]]
        grp_means[gi, ci] <- mean(Y[mk, ci])
        ss_in <- ss_in + sum((Y[mk, ci] - grp_means[gi, ci])^2)
      }
      s2_vec[ci] <- ss_in / max(1, df_res)
    }
    sq <- .squeeze_var_r(s2_vec, df_res)
    df_tot <- df_res + if (is.finite(sq$d0) && sq$d0 < 1e5) sq$d0 else 0

    rows <- vector("list", length(clusters))
    pvals <- numeric(length(clusters))
    for (ci in seq_along(clusters)) {
      if (k_grp == 2L) {
        n0 <- sum(u_grp == levels_vec[[1]])
        n1 <- sum(u_grp == levels_vec[[2]])
        se <- sqrt(sq$var_mod[ci] * (1 / n0 + 1 / n1))
        t_stat <- (grp_means[2, ci] - grp_means[1, ci]) / max(se, 1e-12)
        pv <- 2 * stats::pt(abs(t_stat), df = max(1, df_tot), lower.tail = FALSE)
        p0 <- mean(prop_mat[u_grp == levels_vec[[1]], ci])
        p1 <- mean(prop_mat[u_grp == levels_vec[[2]], ci])
        row <- list(
          cell_type = clusters[[ci]],
          mean_prop_ctrl = round(p0, 5),
          mean_prop_case = round(p1, 5),
          log2_fold_prop = round(log2((p1 + 1e-4) / (p0 + 1e-4)), 4),
          t_moderated = round(t_stat, 4),
          pvalue = pv
        )
        names(row)[2:3] <- c(paste0("mean_prop_", levels_vec[[1]]), paste0("mean_prop_", levels_vec[[2]]))
      } else {
        gm <- mean(Y[, ci])
        ss_b <- sum(vapply(seq_along(levels_vec), function(gi) {
          sum(u_grp == levels_vec[[gi]]) * (grp_means[gi, ci] - gm)^2
        }, numeric(1)))
        f_stat <- (ss_b / max(1L, k_grp - 1L)) / max(sq$var_mod[ci], 1e-12)
        pv <- stats::pf(f_stat, df1 = k_grp - 1L, df2 = max(1, df_tot), lower.tail = FALSE)
        row <- list(cell_type = clusters[[ci]], f_moderated = round(f_stat, 4), pvalue = pv)
        for (gi in seq_along(levels_vec)) {
          row[[paste0("mean_prop_", levels_vec[[gi]])]] <- round(mean(prop_mat[u_grp == levels_vec[[gi]], ci]), 5)
        }
      }
      pvals[ci] <- pv
      rows[[ci]] <- as.data.frame(row, stringsAsFactors = FALSE, check.names = FALSE)
    }

    stats_df <- do.call(rbind, rows)
    stats_df$fdr <- stats::p.adjust(pvals, method = "BH")
    stats_df$significant <- stats_df$fdr < 0.05
    stats_df <- stats_df[order(stats_df$pvalue), , drop = FALSE]

    comp_dir <- dirname(comp_output)
    dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)
    props_path <- file.path(comp_dir, "composition_proportions.tsv")
    props_df <- cbind(
      data.frame(
        sample = sub("\\|.*$", "", units_sorted),
        group = u_grp,
        total_cells = as.integer(totals),
        stringsAsFactors = FALSE
      ),
      round(as.data.frame.matrix(prop_mat), 5)
    )
    utils::write.table(props_df, file = props_path, sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(stats_df, file = comp_output, sep = "\t", quote = FALSE, row.names = FALSE)

    long_df <- do.call(rbind, lapply(seq_along(clusters), function(ci) {
      data.frame(
        sample_label = paste0(props_df$sample, " (", props_df$group, ")"),
        group = u_grp,
        cell_type = clusters[[ci]],
        proportion = prop_mat[, ci],
        stringsAsFactors = FALSE
      )
    }))
    p_bar <- ggplot2::ggplot(long_df, ggplot2::aes(x = sample_label, y = proportion, fill = cell_type)) +
      ggplot2::geom_bar(stat = "identity") +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)) +
      ggplot2::labs(x = sample_column, y = "Cell fraction", title = paste0("Cell composition (", comp_transform, ")"))
    show_plot(p_bar, "composition-stacked-bar", width = max(6, 0.6 * length(units_sorted) + 2.5), height = 4.6)

    top_ct <- head(stats_df$cell_type, min(8L, length(clusters)))
    sub_long <- long_df[long_df$cell_type %in% top_ct, , drop = FALSE]
    p_rep <- ggplot2::ggplot(sub_long, ggplot2::aes(x = cell_type, y = proportion, color = group)) +
      ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.45), size = 2.5) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)) +
      ggplot2::labs(x = NULL, y = "Proportion per sample", title = "Replicate cell-type proportions")
    show_plot(p_rep, "composition-replicates", width = max(6.5, 0.9 * length(top_ct) + 2), height = 4.4)

    analysis_steps <- c(analysis_steps, "composition")
    comp_info <- list(
      transform = comp_transform,
      sample_column = sample_column,
      group_column = group_column,
      cluster_column = cl_col,
      groups = chr(levels_vec),
      replicates_per_group = as.list(rep_counts),
      n_cell_types = length(clusters),
      n_significant = as.integer(sum(stats_df$significant)),
      tables = chr(c(props_path, comp_output))
    )
    cat(sprintf("composition (%s, %d cell types across %d samples)\n",
                comp_transform, length(clusters), length(units_sorted)))
  }
}
