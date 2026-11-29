# JSON contract for sc_geneset.
payload <- list(
  input = tool_input,
  output = tool_output,
  figures = chr(unlist(figure_paths[c("geneset-heatmap")], use.names = FALSE)),
  notes = c(
    chr(analysis_notes),
    "Seurat AddModuleScore adjusts for background expression bins across RNA data layer",
    "pass --genesets_path (.gmt/.json/2-col TSV) for MSigDB Hallmark, Reactome, or custom signatures"
  )
)
if (!is.null(gs_info)) {
  for (nm in names(gs_info)) payload[[nm]] <- gs_info[[nm]]
}
emit(payload)
