# JSON contract for sc_regulon.
payload <- list(
  input = tool_input,
  output = tool_output,
  figures = chr(unlist(figure_paths[c("regulon-heatmap")], use.names = FALSE)),
  notes = c(
    chr(analysis_notes),
    "expression-based regulon activity reflects target co-expression, not direct chromatin occupancy",
    "pass --regulons_path (CollecTRI/DoRothEA TSV or .gmt via sc_fetch_genesets) to test an expanded TF panel"
  )
)
if (!is.null(reg_info)) {
  for (nm in names(reg_info)) payload[[nm]] <- reg_info[[nm]]
}
emit(payload)
