# JSON contract for sc_py_composition.
emit(
    {
        "input": tool_input,
        "output": tool_output,
        **(comp_info or {}),
        "figures": [
            f
            for f in (
                figure_paths.get("composition-stacked-bar"),
                figure_paths.get("composition-replicates"),
            )
            if f
        ],
        "notes": analysis_notes
        + [
            "proportions sum to 1 within each sample: compositional closure means an expansion of one cell type shifts relative fractions of others",
            "replicates (not single cells) are the statistical unit",
        ],
    }
)
