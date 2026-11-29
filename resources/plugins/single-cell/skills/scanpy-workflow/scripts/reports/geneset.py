# JSON contract for sc_py_geneset.
emit(
    {
        "input": tool_input,
        "output": tool_output,
        **(gs_info or {}),
        "figures": [f for f in (figure_paths.get("geneset-heatmap"),) if f],
        "notes": analysis_notes
        + [
            "module scores control for background expression bins and are relative across genes in the dataset",
            "pass --genesets_path (.gmt/.json/TSV) for MSigDB Hallmark, Reactome, or custom signatures",
        ],
    }
)
