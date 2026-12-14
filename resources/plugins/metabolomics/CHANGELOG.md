# Changelog

## 1.0.0 (2026-12-14)

- Rewrite `metabolomics` plugin into pure **R/Bioconductor (`RforMassSpectrometry`)** 4-skill architecture aligned with `bulk-rna-seq` (`environments/environment.yml` + `environments/r.yaml`, shared `lib/_common.R` with `optparse` + `phikit.R`, `tools.yaml` per stage skill).
- Split legacy monolithic `lcms-workflow` into 4 focused skills:
  - `metabolomics-workflow`: upstream triage & honest boundary routing.
  - `metabolomics-preprocess`: adds `mb_xcms.R` (raw centroided `mzML`/`mzXML`/`CDF` peak picking, RT alignment, correspondence, gap-filling & MS2 MGF extraction via `MsExperiment` + `xcms`), plus `mb_inspect.R`, `mb_qc.R` (with blank fold-change filtering), `mb_drift_correct.R` (multi-batch QC-RLSC robust LOESS), and `mb_preprocess.R` (`half_min`/`min`/`knn`/`qrilc`/`zero`, `pqn`/`tic`/`median`/`is`, `log2`/`log10`/`glog`).
  - `metabolomics-stats`: `mb_multivariate.R` (PCA + `ropls` PLS-DA & binary OPLS-DA with VIP, $R^2Y$/$Q^2$, permutation $p$, S-plot), `mb_univariate.R` (scale-aware Welch/Wilcoxon, paired tests, ANOVA/Kruskal-Wallis, and `limma` empirical Bayes covariate-adjusted models + BH FDR + volcano), and `mb_plot.R` (`pheatmap` z-score clustered heatmap).
  - `metabolomics-annotation-pathway`: `mb_annotate.R` (MSI Level 3 `13C` isotope/ESI adduct/neutral-loss grouping & exact-mass DB matching), `mb_ms2_match.R` (MSI Level 2 MSP/MGF cosine matching + mirror plot), `mb_fetch_pathways.R` (CC0 Reactome ChEBI fetcher), and `mb_pathway.R` (ORA `ids`, mummichog permutation `masses`, and `lipid_class` enrichment + dotplot).
- Removed legacy Python `lcms-workflow`, `environments/pyproject.toml`, `environments/uv.lock`, and redundant `references/analysis-playbook.md` / `schemas/`.

## 0.4.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.4.0 (2026-11-29)

- 新增 `mb_fetch_pathways`：按需从 Reactome 官方公开 CC0 源（`ChEBI2Reactome.txt` / `ChEBI2Reactome_All_Levels.txt`）下载指定物种的 ChEBI 代谢物-通路映射并做 SHA-256 缓存，输出直接兼容 `mb_pathway --mode ids --mapping` 的标准两列 TSV（支持 `CHEBI:` 前缀、纯数字 ID 或双风格兼容）。

## 0.3.0 (2026-11-28)

- `mb_multivariate` 新增二分类 OPLS-DA（Trygg & Wold 2002 NIPALS 正交信号过滤）：支持 `--method`（`auto`/`plsda`/`oplsda`/`both`）与 `--n_ortho`，分离预测组分 `t_pred` 与正交组分 `t_orth`，输出 `oplsda-scores.tsv`、`oplsda-splot.tsv`（`p_cov` / `p_corr` / `vip_pred`）及 `oplsda-scores.png`、`oplsda-splot.png`，并带 LOO / 7-fold Q2 与置换检验。
- `mb_univariate` 新增配对检验（`--paired_col`，支持配对 t 检验与 Wilcoxon 符号秩检验）与多协变量线性回归校正（`--covariates` / `--test ols`，自动校正批次、年龄、性别等混杂因素）。
- `mb_pathway` 新增 `mode=lipid_class`（无需内置商业数据库即可从 `univariate-table.tsv` 或脂质列表解析 `PC`/`PE`/`TG`/`SM`/`Cer`/`LPC`/`CL` 等头基类别、`SFA/MUFA/PUFA` 不饱和度及碳链长度富集，执行超几何检验 + BH FDR）。

## 0.2.0 (2026-11-27)

- 新增 `mb_drift_correct`（QC-RLSC 鲁棒 LOESS 信号漂移校正）：按进样顺序对每个特征在 QC 样本上拟合纯 NumPy tricube + bisquare IRLS 局部加权回归趋势，并归一化全样本信号，输出校正后特征矩阵（`valueSemantics: normalized`）、校正前后 QC RSD 对比与拯救特征统计，以及 QC RSD 散点/PCA 紧缩对比图。

## 0.1.1 (2026-11-24)

- `mb_preprocess` 与 `mb_univariate` 新增 `scientificContext` 语义输出（按处理步骤自动标记 `log_transformed` / `normalized` / `raw_intensity` + `sampleIds`，以及单变量检验表的 `de_stats`），同步更新输出 JSON Schema。

## 0.1.0 (2026-11-20)

首个版本：非靶向 LC-MS 特征表下游脚本链 + 知识层，不做 notebook 渲染器，
不做上游峰提取（仓库暂无 msconvert/xcms/MZmine/MS-DIAL wrapper，报缺口）。

- 新插件 `metabolomics`，`toolPrefix: mb`，智能体 `Metabolomics`，私有环境
  `metabolomics`（Python 3.13 + pandas/numpy/scipy/matplotlib-base，与
  metagenomics 同栈；三平台显式 lock，micromamba 2.1.1 dry-run 求解）。
- 新技能 `lcms-workflow`（9 个工具）：
  - `mb_inspect`：厂商导出识别（xcms/MZmine/MS-DIAL/MetaboAnalyst/通用）、
    metadata/MSP/MGF/映射/质量库/列表分类、RT 单位推断、QC/blank 识别。
  - `mb_qc`：QC RSD（默认 30%）+ 检出率（默认 0.8）过滤，无 QC 样本即失败；
    产过滤矩阵 + 逐特征报告 + RSD 分布图。
  - `mb_preprocess`：固定顺序 impute→normalize→transform；NaN 与 0 均视为
    缺失；归一 tic/median/pqn/is；log 拒绝零/缺失。
  - `mb_multivariate`：PCA（SVD）+ PLS-DA（原创 numpy NIPALS PLS2）、
    uv/pareto 缩放、VIP、R2Y/Q2 cum（LOO，n>50 改 7-fold，折内重缩放）、
    种子标签置换 Q2/R2Y 经验 p；OPLS-DA 报缺口。
  - `mb_univariate`：Welch/Wilcoxon/Kruskal-Wallis + BH FDR + FC（logged
    标志）+ 火山图。
  - `mb_annotate`：13C 同位素、pos/neg 加合物对、H2O/CO2 中性丢失，
    ppm+RT 容差（秒/分自动换算），union-find 伪谱分组（加合物对推导中性
    质量共识）；MSI level 3 caveat。
  - `mb_ms2_match`：MSP（NIST/MoNA/RIKEN 方言）/MGF 解析、前体 ppm 门、
    sqrt 强度 + 贪心碎片配对余弦；MSI level 2 caveat。
  - `mb_pathway`：不内置数据库；ids 模式单侧超几何 + BH；masses 模式
    mummichog 式加合物假设匹配 + 背景 m/z 种子置换经验 p + BH。
  - `mb_plot`：方差 top N 热图，log10 + 平均连接层次聚类（行/列/both）。
- 知识层：analysis-playbook（调用→读→决定→红线）、9 篇 step-notes、
  source-map（book CC-BY-4.0 署名；两篇知乎 403 不可访问已注明；经典方法
  引文均为思路级，全部 prose 与代码原创）。
- 全部产物带 artifact 描述符（contract 1.0.0）。
- 仓库级测试 `tests/test_metabolomics_plugin.py`；登记 SOURCE.json 与
  根 README 计数（插件 5→6，插件内技能 9→10）。