# Changelog

## 1.5.0

- Extracted `omics-visualization` tool declarations (`viz_catalog`, `viz_profile`, `viz_prepare`, `viz_render`) from `SKILL.md` frontmatter into `skills/omics-visualization/tools.yaml`.
- Flattened `environments/visualization/` to `environments/{environment.yml,r.yaml}` and declared `r: environments/r.yaml` in `phi-package.yaml` (removing legacy conda `locks/`).

## 1.4.0 (2026-12-09)

- Rename the private environment to the plugin's full name (`viz` → `visualization`); skills and agents now reference `plugin:visualization`. The environment content and locks are unchanged; after upgrading, Phi builds the renamed environment once and garbage-collects the old one.

## 1.3.2 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 1.3.1 (2026-11-27)

- 模板画廊同时列出每个模板目录下的 `preview_<name>.png` CONFIG 变体图（沿用同一模板 id，标题带变体名），插件页现在能看到已有的 82 张变体；`scripts/layouts/` 的布局审核图仍排除在外，逃逸出模板目录的符号链接和 `preview_.png` 一类无名文件会被跳过。
- `create-template` 注册清单补充可选的变体图说明。

## 1.3.0 (2026-11-25)

- 将组学绘图专精 R/Bioconductor/GitHub 源码包环境从共享 `phi:r@1` 迁回插件私有锁定环境 `plugin:viz`（`environments/viz/`），使基础 `phi-r` 保持轻量，同时允许绘图模板依赖随插件独立演进。

## 1.2.2 (2026-11-11)

- `tree-phylo-rings` 把扇形开口锁成精确 90°（原先 ggtree `open.angle` 会多出约半个 tip）。

## 1.2.1 (2026-11-11)

- 压缩全部模板预览图，插件下载体积更小。
- 新增原创内容的 MIT 许可，以及 loading.io 调色板的来源声明。
- 修复 `bar/upset` 和 `scatter/umap_atlas` 的分段标记，智能体现在能读到它们的配置和数据准备段。
- 修复 `scatter/variate_panel`、`radar/basic` 和 `line/ridge` 的示例说明，文件头里的命令可以照写直接运行。

## 1.2.0 (2026-11-06)

- 模板扩充到 211 个，智能体按目录精确选择模板。
- 提供 CONFIG 预览变体，并拆分容易混淆的图表类型。
