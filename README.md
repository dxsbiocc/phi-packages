# Phi Packages

**中文** | [English](README.en.md)

Phi 的独立公开内容仓库，保存可安装领域能力的源码。

## 当前内容

| 内容 | 数量 |
| --- | ---: |
| 独立 skills | 21 |
| MCP connector 定义 | 31 |
| Phi 复合插件 | 24 |
| 插件内 skills | 33 |
| Wrapper 适配器 | 2209 |

### 六大领域能力总览

| 领域 | 复合插件（Plugins） | 对应组学 MCP 服务 | 核心 Skills / Wrappers 能力 |
| --- | --- | --- | --- |
| 转录组与单细胞 | `bulk-rna-seq`, `single-cell`, `spatial-transcriptomics` | `transcriptomics`, `omics-sniffer` | 差异表达、scRNA-seq 聚类/注释、空间转录组分析与 nf-core 流程 |
| 基因组与表观调控 | `genomics`, `single-cell-atac`, `chromatin-profiling`, `methylation`, `statistical-genetics` | `epigenomics`, `clinical-variants`, `gene-pathway` | 变异注释、ENCODE cCRE/保守性/JASPAR motif、ATAC/ChIP-seq、甲基化与 GWAS |
| 蛋白结构与多组学 | `proteomics`, `protein-design`, `metabolomics`, `multi-omics` | `protein-structure`, `proteomics`, `metabolomics` | UniProt/AlphaFold DB、Foldseek 3D 结构同源检索、蛋白/代谢组定量与多组学整合 |
| 药物发现与临床转化 | `drug-discovery`, `pharmacogenomics`, `clinical`, `clinical-germline`, `mendelian-randomization` | `drug-chemistry`, `pharmacogenomics`, `cancer-omics`, `clinical-trials` | ChEMBL/PubChem、药物基因组、肿瘤组学、临床试验检索与孟德尔随机化 |
| 免疫、微生物与湿实验 | `immunoinformatics`, `metagenomics`, `crispr`, `molecular-cloning`, `wetlab-assay` | `omics-sniffer`, `gene-pathway` | 免疫组库与表位分析、宏基因组、CRISPR 筛选、分子克隆与实验设计 |
| 文献、可视化与平台治理 | `literature-library`, `visualization` | `literature`, `pubmed`, `biorxiv` | 跨库文献与预印本检索、出版级科研绘图、`compute-preflight` 与 `credentials` 安全护栏 |

### 跨插件端到端工作流矩阵

| 研究场景 | 串联插件 / MCP 链路 | 典型产出 |
| --- | --- | --- |
| 非编码 GWAS 位点到靶基因与调控机制 | `statistical-genetics` → `epigenomics`（cCRE / phyloP / JASPAR）→ `gene-pathway` → `visualization` | 候选增强子、受扰动 TF motif 列表与出版级位点轨图 |
| 未知蛋白功能与 3D 结构同源挖掘 | `protein-structure`（UniProt / AlphaFold DB / Foldseek 9 库）→ `protein-design` → `drug-chemistry` | 3D 结构同源命中表、功能域注释与候选配体清单 |
| 肿瘤队列多组学与药物敏感性分层 | `cancer-omics` + `bulk-rna-seq` → `pharmacogenomics` → `clinical-trials` → `visualization` | 分子分型队列、药物基因组证据与在研临床试验对照表 |
| 单细胞免疫亚群跨组织验证与文献综述 | `omics-sniffer` → `single-cell` → `immunoinformatics` → `literature-library`（PubMed / bioRxiv） | 跨数据集细胞注释结果、标志基因富集与溯源文献综述 |

```text
resources/
  skills/                独立技能、参考资料和脚本
  connectors/            MCP 连接器声明
  plugins/               Visualization、literature-library、single-cell、single-cell-atac、chromatin-profiling、metagenomics、spatial-transcriptomics、metabolomics、protein-design、bulk-rna-seq、proteomics、genomics、clinical、multi-omics、methylation、mendelian-randomization、pharmacogenomics、crispr、molecular-cloning、wetlab-assay、immunoinformatics、drug-discovery、statistical-genetics 与 clinical-germline 插件及其组件
  wrappers/              Nextflow module、subworkflow、workflow 和适配器
docs/
  contracts/             Phi 内容契约参考快照
  design/                内容分发、运行环境和 wrapper 设计
  decisions/             已记录的分发决策
  roadmap/               内容分发实施计划参考
SOURCE.json              导入来源、版本、范围和排除项
```

每个可安装包独立管理版本；仓库的提交或发布版本不要求所有内容包同步升级。

## 与 Phi 主程序的关系

主程序仓库：[dxsbiocc/phi](https://github.com/dxsbiocc/phi)。

这次导入是当前受 Git 跟踪文件的工作区快照，来源提交及纳入的未提交内容见
[SOURCE.json](SOURCE.json)。Phi 中可安装的领域内容默认从官网 `phi-site` 提供的标准在线注册表获取。

官方软件源 API：`https://phi.omicsagent.cn/api/registry/`（[index.json](https://phi.omicsagent.cn/api/registry/index.json)）。
浏览目录时获取索引、图标和 connector 元数据；点击安装后才下载对应归档（按 `sha256` 校验）与必要依赖，
并安装到 `~/.phi` 的受管理路径。
构建、校验与安装位置见[发布说明](docs/publishing.md)。
核心运行时代码、安装器、校验器及应用界面留在 Phi 主仓库。

Phi 官方共享环境和应用级色板由主程序提供，本仓库不复制其核心定义。
插件自身运行所需的资源仍随插件保存；`docs/` 中的契约和设计为参考快照，
仍以 Phi 主仓库中的定义为准。
运行时二进制、环境安装目录、账户凭据及运行产物未导入。

## 分发边界

本仓库只保存 skill、connector、插件、wrapper 及它们自身必需的资源。
应用级 `resources/palettes/` 和核心 `resources/runtime/` 不属于内容分发范围。
差异表达 wrapper 的旧本地镜像目录已移除，其依赖迁移说明见
[差异表达依赖](resources/wrappers/modules/local/differential-expression/README.md)。

边界检查：`node --test tests/content-boundaries.test.mjs`。

## 导入边界与第三方内容

- `resources/plugins/office/` 暂未导入：其中 `skills/xlsx/LICENSE.txt`、`skills/pptx/LICENSE.txt`
  保留了限制复制和第三方分发的专有许可声明，因此本次未公开分发现有完整 Office 包。
  `skills/pdf/LICENSE.txt` 是 Apache 2.0；整包排除不表示每个组件采用相同许可。
  获得相应授权或替换受限组件后，才能把完整包纳入本次公开分发范围。
  本机已安装的 Office 仍显示在 Phi 的“全部插件”和“已安装”列表中。
- `resources/skills/create-wrapper/` 留在 Phi：它属于引擎内置创作技能。
- 保留已导入文件原有的许可证、引用、作者和上游来源记录。本仓库包含 nf-core 等上游内容；
  导入不改变其原有许可条件。
- 本仓库中由本项目原创的内容采用 [MIT 许可证](LICENSE)。上述导入的第三方内容不在其内，
  仍按各自原有的许可证和 [SOURCE.json](SOURCE.json) 记录的来源使用。科研绘图插件的配色目录
  就是其中一例，见[配色来源声明](resources/plugins/visualization/skills/omics-visualization/references/palettes/NOTICE.md)。

完整边界见 [SOURCE.json](SOURCE.json)，初始快照的检查结果见 [VALIDATION.md](VALIDATION.md)。

## 内容约定

- 尽量沿用现有目录布局及内容格式；包清单遵循 [Package contract](docs/contracts/package.md)。
- 独立 skill 放在 `resources/skills/<name>/`。`SKILL.md` 遵循 [Skill contract](docs/contracts/skill.md)，目录名等于 frontmatter 的 `name`。
- Wrapper 保留其 include 目标、辅助文件和测试数据，避免只复制适配器造成依赖丢失。
- 修改插件时同时核对组件引用；本地 MCP 服务仍在用户机器的受管理环境中运行。
- 不提交密钥、账户配置、环境安装目录或 Nextflow 运行结果。
- 包自身的默认 `icon.svg`、`icon.png`、`icon.webp`、`icon.jpg` 或 `icon.jpeg` 随内容分发；约定与现有品牌图标来源见 [内容图标](docs/content-icons.md)。

## 组学 MCP 服务

`mcp-servers/` 是十五个自建的只读生物医学与组学 MCP 服务（转录组与单细胞、癌症组学、表观基因组、蛋白质组、代谢组、药物基因组、统一文献、PubMed、bioRxiv/medRxiv、Clinical Trials、临床变异、蛋白质结构、基因与通路、药物化学，以及跨源公开组学检索引擎 Omics Sniffer），全部十五个服务的公开 HTTPS 网关路径在 `https://phi.omicsagent.cn/{transcriptomics,cancer,epigenomics,proteomics,metabolomics,pharmacogenomics,literature,pubmed,biorxiv,clinical-trials,variants,structures,pathways,chemistry,omics-sniffer}/mcp`，均已在 `resources/connectors/` 配齐英文连接器定义（connector 计数为 31）。Omics Sniffer 与药物基因组服务均严格采用代码与数据分离设计，分别读取 `data-pipelines/omics-sniffer` 与 `data-pipelines/pharmacogenomics` 产出的只读 Parquet 快照。本地 stdio/HTTP、Docker 联合编排与自动同步见 [mcp-servers/README.md](mcp-servers/README.md) 与 [data-pipelines/omics-sniffer/README.md](data-pipelines/omics-sniffer/README.md)。
