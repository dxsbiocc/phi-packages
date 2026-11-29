# JSON contract for sc_integrate.
payload <- list(
  input = tool_input,
  output = tool_output,
  cluster_columns = chr(cluster_columns),
  figures = chr(unlist(figure_paths[c("integrate-before-after")], use.names = FALSE)),
  notes = c(
    chr(analysis_notes),
    "marker detection and pseudobulk differential expression should still read unintegrated RNA counts/data layers"
  )
)
if (!is.null(integration_info)) {
  for (nm in names(integration_info)) payload[[nm]] <- integration_info[[nm]]
}
emit(payload)
