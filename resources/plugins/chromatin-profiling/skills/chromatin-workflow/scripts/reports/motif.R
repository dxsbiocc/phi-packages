# JSON contract for chip_motif.
if (is.null(motif_result)) {
  emit(list(input = tool_input, output = tool_output,
            error = "no motif result was produced", steps = chr(analysis_steps)))
} else {
  emit(list(
    input = tool_input,
    output = tool_output,
    resource = motif_result$resource,
    background_source = motif_result$background_source,
    motif_window = motif_result$motif_window,
    min_score = motif_result$min_score,
    n_peaks_scanned = motif_result$n_peaks_scanned,
    n_background = motif_result$n_background,
    n_motifs_tested = motif_result$n_motifs_tested,
    n_significant = motif_result$n_significant,
    table = motif_result$table,
    top_motifs = motif_result$top_motifs,
    figures = chr(unlist(figure_paths, use.names = FALSE)),
    steps = chr(analysis_steps)
  ))
}
