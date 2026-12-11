# Scientific Plotting Plugin

This plugin provides:

- `agents/Visualization.md`: the dedicated Visualization plotting agent.
- `skills/omics-visualization/`: the scientific plotting templates and scripts that draw user data with existing templates.
- `skills/create-template/`: turns a figure into a reusable template and registers it in the omics-visualization catalog. It does not draw user data with existing templates and has no scripts of its own.
- `environments/visualization/`: the plugin-private R 4.4 + Python 3.12 environment (`plugin:visualization`) used by the `Visualization` agent and the `omics-visualization` skill across all 211 plotting templates.

`create-template` declares no environment of its own. Validation commands such as `python3 scripts/validate_template_contracts.py` run from the installed `omics-visualization` skill root inside `plugin:visualization`.

## Plot template gallery

`skills/omics-visualization/references/template_gallery.json` lists every plotting template in the catalog, its `preview.png`, and any sibling `preview_<name>.png` drawings of that same template. Variants keep the same template `id` and suffix the title with the variant name. When the installed scientific plotting plugin is viewed, the plugin page reads this list and shows the template gallery by figure family. Previews are transparent PNGs, and the gallery uses a white background so that blank areas are not mistaken for black. These images are template examples, not plots of user data. The layout audit images under `scripts/layouts/` are not plotting templates and do not enter the gallery; symlinks escaping the template directory and unnamed `preview_.png` files are skipped.

After adding or renaming a template, regenerate and validate from the omics-visualization skill root:

```bash
python3 scripts/build_template_gallery.py
python3 scripts/validate_template_contracts.py --json
```
