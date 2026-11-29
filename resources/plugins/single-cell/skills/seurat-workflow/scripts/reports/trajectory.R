# JSON contract for sc_trajectory.
payload <- list(
  input = tool_input,
  output = tool_output,
  figures = chr(unlist(figure_paths[c("trajectory-paga", "trajectory-pseudotime")], use.names = FALSE)),
  notes = c(
    chr(analysis_notes),
    "pseudotime is a relative diffusion rank rooted in root_cluster, not a chronological clock",
    "unreachable cells in disconnected graph components receive NA pseudotime"
  )
)
if (!is.null(traj_info)) {
  for (nm in names(traj_info)) payload[[nm]] <- traj_info[[nm]]
}
emit(payload)
