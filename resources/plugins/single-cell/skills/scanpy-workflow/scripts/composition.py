#!/usr/bin/env python3
"""Thin adapter for sc_py_composition: flags -> config globals -> fragments -> JSON report."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import emit, fail, flag_int, flag_req, flag_str, parse_flags
from _fragments import run_fragments, run_report

flags = parse_flags()
input_path = flag_req(flags, "input")
group_column = flag_req(flags, "group_column")

namespace = {
    "data_path": input_path,
    "project_name": flag_str(flags, "project", "phi"),
    "output_object": None,
    "figures_dir": flag_str(flags, "figures_dir"),
    "min_genes": None,
    "sample_column": flag_str(flags, "sample_column", "sample"),
    "group_column": group_column,
    "cluster_column": flag_str(flags, "cluster_column", flag_str(flags, "group_by", "cell_type")),
    "group_by": flag_str(flags, "cluster_column", flag_str(flags, "group_by", "cell_type")),
    "comp_case": flag_str(flags, "case"),
    "comp_control": flag_str(flags, "control"),
    "comp_transform": flag_str(flags, "transform", "logit"),
    "min_cells": flag_int(flags, "min_cells", 10),
    "comp_output": flag_str(flags, "comp_output", "composition/composition_da_stats.tsv"),
    "seed": flag_int(flags, "seed", 42),
    "plot_tag": "before",
    "emit": emit,
    "tool_input": input_path,
    "tool_output": None,
}

try:
    run_fragments(["setup", "load", "composition"], namespace)
except ValueError as error:
    fail(str(error))
run_report("composition", namespace)
