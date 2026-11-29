# JSON contract for sc_composition.
payload <- list(
  input = tool_input,
  output = tool_output,
  figures = chr(unlist(figure_paths[c("composition-stacked-bar", "composition-replicates")], use.names = FALSE)),
  notes = c(
    chr(analysis_notes),
    "proportions sum to 1 within each replicate sample; interpret shifts in light of compositional closure",
    "biological replicates (not single cells) are the statistical unit"
  )
)
if (!is.null(comp_info)) {
  for (nm in names(comp_info)) payload[[nm]] <- comp_info[[nm]]
}
emit(payload)
