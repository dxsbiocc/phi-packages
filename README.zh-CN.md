# Phi Packages

[English](README.md) | **简体中文**

[官方网站](https://phi.omicsagent.cn) · [软件源索引](https://phi.omicsagent.cn/api/registry/index.json) · [Phi 主程序](https://github.com/dxsbiocc/phi) · [MIT 许可证](LICENSE)

## 关于本项目

**Phi Packages** 是 **[Phi](https://phi.omicsagent.cn)**（AI 原生生物信息学与生物医学科研工作台）的官方公开内容仓库，统一维护可安装领域插件、独立技能（Skills）、Model Context Protocol（MCP）连接器、自建组学 MCP 服务及 Nextflow 流程封装（Wrappers）的源码、契约规范、矢量图标与验证测试套件。

访问官网 **[phi.omicsagent.cn](https://phi.omicsagent.cn)** 获取桌面端安装包、在线目录与完整文档。

## 仓库内容总览

| 内容类别 | 数量 |
| --- | ---: |
| Phi 复合领域插件 | 25 |
| 插件内置 Skills | 83 |
| 独立 Skills | 20 |
| MCP Connector 定义 | 32 |
| 自建只读组学 / 生物医学 MCP 服务 | 15 |
| Nextflow Wrapper 适配器 | 2,215 |

每个可安装包独立维护版本号；仓库的提交或发布不要求全部内容包同步升级。

## 领域插件目录

`resources/plugins/` 下的全部 25 个复合插件均配备统一风格的矢量图标、领域技能定义、可执行分析脚本与参考文档。

### 转录组、单细胞与空间组学

| 图标 | 插件 | 对应 MCP 服务 | 核心能力 |
| :---: | --- | --- | --- |
| <img src="resources/plugins/bulk-rna-seq/icon.svg" width="22" height="22" alt="bulk-rna-seq" /> | [`bulk-rna-seq`](resources/plugins/bulk-rna-seq) | `transcriptomics`, `omics-sniffer` | 差异表达、批次校正、GSEA/ORA、WGCNA 共表达、调控子与肿瘤微环境反卷积 |
| <img src="resources/plugins/single-cell/icon.svg" width="22" height="22" alt="single-cell" /> | [`single-cell`](resources/plugins/single-cell) | `transcriptomics`, `omics-sniffer` | scRNA-seq 质控、多样本整合、聚类注释、拟时序轨迹与细胞通讯 |
| <img src="resources/plugins/spatial-transcriptomics/icon.svg" width="22" height="22" alt="spatial-transcriptomics" /> | [`spatial-transcriptomics`](resources/plugins/spatial-transcriptomics) | `transcriptomics`, `omics-sniffer` | 空间功能域识别、空间高变基因、细胞反卷积与配体-受体邻域互作 |
| <img src="resources/plugins/computational-pathology/icon.svg" width="22" height="22" alt="computational-pathology" /> | [`computational-pathology`](resources/plugins/computational-pathology) | `cancer-omics`, `omics-sniffer` | WSI 切片质控与分块、玻片级特征池化、患者级无泄漏 MIL 与 H&E-空间配准 |

### 基因组与表观调控

| 图标 | 插件 | 对应 MCP 服务 | 核心能力 |
| :---: | --- | --- | --- |
| <img src="resources/plugins/genomics/icon.svg" width="22" height="22" alt="genomics" /> | [`genomics`](resources/plugins/genomics) | `clinical-variants`, `cancer-omics` | 体细胞变异与 MAF 分析、突变特征谱、CNV、TMB 与生存分层 |
| <img src="resources/plugins/single-cell-atac/icon.svg" width="22" height="22" alt="single-cell-atac" /> | [`single-cell-atac`](resources/plugins/single-cell-atac) | `epigenomics`, `transcriptomics` | scATAC-seq 质控、LSI/UMAP、峰识别、Motif 富集、足迹分析与基因活性评分 |
| <img src="resources/plugins/chromatin-profiling/icon.svg" width="22" height="22" alt="chromatin-profiling" /> | [`chromatin-profiling`](resources/plugins/chromatin-profiling) | `epigenomics`, `gene-pathway` | ChIP-seq / CUT&Tag 峰质控、Spike-in 归一化、差异结合与 Motif 发现 |
| <img src="resources/plugins/methylation/icon.svg" width="22" height="22" alt="methylation" /> | [`methylation`](resources/plugins/methylation) | `epigenomics`, `gene-pathway` | 芯片/重亚硫酸盐质控、DMP/DMR 检测、表观遗传时钟、细胞比例反卷积与通路注释 |
| <img src="resources/plugins/statistical-genetics/icon.svg" width="22" height="22" alt="statistical-genetics" /> | [`statistical-genetics`](resources/plugins/statistical-genetics) | `epigenomics`, `clinical-variants` | GWAS 质控与荟萃分析、LD 聚类、精细定位、共定位、LDSC 与多基因风险评分（PRS） |

### 蛋白质组、结构与多组学整合

| 图标 | 插件 | 对应 MCP 服务 | 核心能力 |
| :---: | --- | --- | --- |
| <img src="resources/plugins/proteomics/icon.svg" width="22" height="22" alt="proteomics" /> | [`proteomics`](resources/plugins/proteomics) | `proteomics`, `protein-structure` | DIA/TMT 定量、缺失值填补、差异蛋白、翻译后修饰/激酶富集与 PPI 网络 |
| <img src="resources/plugins/protein-design/icon.svg" width="22" height="22" alt="protein-design" /> | [`protein-design`](resources/plugins/protein-design) | `protein-structure` | UniProt/AlphaFold DB 与 Foldseek 3D 结构同源检索、结合体设计与结构评估 |
| <img src="resources/plugins/metabolomics/icon.svg" width="22" height="22" alt="metabolomics" /> | [`metabolomics`](resources/plugins/metabolomics) | `metabolomics`, `gene-pathway` | LC-MS 质控、QC-RLSC 漂移校正、二级谱图匹配、同位素示踪与代谢通路富集 |
| <img src="resources/plugins/multi-omics/icon.svg" width="22" height="22" alt="multi-omics" /> | [`multi-omics`](resources/plugins/multi-omics) | `transcriptomics`, `proteomics`, `metabolomics` | MOFA/DIABLO 多组学整合、跨组学关联、SNF 分子分型与一致性聚类 |

### 药物发现与临床转化

| 图标 | 插件 | 对应 MCP 服务 | 核心能力 |
| :---: | --- | --- | --- |
| <img src="resources/plugins/drug-discovery/icon.svg" width="22" height="22" alt="drug-discovery" /> | [`drug-discovery`](resources/plugins/drug-discovery) | `drug-chemistry`, `protein-structure` | ADMET 过滤、骨架与 MMP 分析、分子对接重打分、QSAR 建模与苗头化合物排序 |
| <img src="resources/plugins/pharmacogenomics/icon.svg" width="22" height="22" alt="pharmacogenomics" /> | [`pharmacogenomics`](resources/plugins/pharmacogenomics) | `pharmacogenomics`, `cancer-omics` | 剂量-效应曲线拟合、药敏生物标志物挖掘、联合协同评分与无泄漏交叉验证 |
| <img src="resources/plugins/clinical/icon.svg" width="22" height="22" alt="clinical" /> | [`clinical`](resources/plugins/clinical) | `clinical-trials`, `cancer-omics` | 生存/竞争风险模型、倾向性评分（PSM/IPTW）、Meta 分析、RCS、列线图与样本量估算 |
| <img src="resources/plugins/clinical-germline/icon.svg" width="22" height="22" alt="clinical-germline" /> | [`clinical-germline`](resources/plugins/clinical-germline) | `clinical-variants`, `pharmacogenomics` | ACMG/AMP 致病性分级、家系共分离、SV/CNV 解读与药物基因组星号等位基因分型 |
| <img src="resources/plugins/mendelian-randomization/icon.svg" width="22" height="22" alt="mendelian-randomization" /> | [`mendelian-randomization`](resources/plugins/mendelian-randomization) | `epigenomics`, `clinical-variants` | 工具变量协调、IVW/Egger/MR-PRESSO、多变量 MR、Steiger 方向性检验与中介 MR |

### 免疫、微生物组与湿实验

| 图标 | 插件 | 对应 MCP 服务 | 核心能力 |
| :---: | --- | --- | --- |
| <img src="resources/plugins/immunoinformatics/icon.svg" width="22" height="22" alt="immunoinformatics" /> | [`immunoinformatics`](resources/plugins/immunoinformatics) | `omics-sniffer`, `gene-pathway` | TCR/BCR 免疫组库多样性、Motif 富集、HLA 分型与新抗原优先级排序 |
| <img src="resources/plugins/metagenomics/icon.svg" width="22" height="22" alt="metagenomics" /> | [`metagenomics`](resources/plugins/metagenomics) | `omics-sniffer`, `gene-pathway` | 污染去除、Alpha/Beta/UniFrac 多样性、组成型差异分析、MAG 质控与耐药特征 |
| <img src="resources/plugins/crispr/icon.svg" width="22" height="22" alt="crispr" /> | [`crispr`](resources/plugins/crispr) | `gene-pathway` | sgRNA 文库设计、脱靶评估、筛选质控与必需基因识别、编辑效率与遗传互作分析 |
| <img src="resources/plugins/molecular-cloning/icon.svg" width="22" height="22" alt="molecular-cloning" /> | [`molecular-cloning`](resources/plugins/molecular-cloning) | `gene-pathway` | 引物与 Golden Gate/Gibson 组装设计、酶切图谱、密码子优化与 Sanger 测序质控 |
| <img src="resources/plugins/wetlab-assay/icon.svg" width="22" height="22" alt="wetlab-assay" /> | [`wetlab-assay`](resources/plugins/wetlab-assay) | `gene-pathway` | qPCR ΔΔCt、ELISA 四/五参数标准曲线、酶动力学、孔板质控与实验统计效能评估 |

### 文献、科研绘图与平台治理

| 图标 | 插件 | 对应 MCP 服务 | 核心能力 |
| :---: | --- | --- | --- |
| <img src="resources/plugins/literature-library/icon.svg" width="22" height="22" alt="literature-library" /> | [`literature-library`](resources/plugins/literature-library) | `literature`, `pubmed`, `biorxiv` | 跨库文献与预印本检索、引文综合分析与本地文献库索引 |
| <img src="resources/plugins/visualization/icon.svg" width="22" height="22" alt="visualization" /> | [`visualization`](resources/plugins/visualization) | — | 出版级科研图表、多面板组合排版与期刊规范配色体系 |

## 跨插件端到端工作流矩阵

| 研究场景 | 串联插件 / MCP 链路 | 典型产出 |
| --- | --- | --- |
| 非编码 GWAS 位点到靶基因与调控机制 | `statistical-genetics` → `epigenomics`（cCRE / phyloP / JASPAR）→ `gene-pathway` → `visualization` | 候选增强子、受扰动 TF motif 列表与出版级位点轨图 |
| 未知蛋白功能与 3D 结构同源挖掘 | `protein-structure`（UniProt / AlphaFold DB / Foldseek）→ `protein-design` → `drug-chemistry` | 3D 结构同源命中表、功能域注释与候选配体清单 |
| 肿瘤队列多组学与药物敏感性分层 | `cancer-omics` + `bulk-rna-seq` + `computational-pathology` → `pharmacogenomics` → `clinical-trials` → `visualization` | 分子与病理分型队列、药物基因组证据与在研临床试验对照表 |
| 单细胞免疫亚群跨组织验证与文献综述 | `omics-sniffer` → `single-cell` → `immunoinformatics` → `literature-library`（PubMed / bioRxiv） | 跨数据集细胞注释结果、标志基因富集与溯源文献综述 |

## 仓库目录结构

```text
resources/
  plugins/               25 个复合领域插件（技能、脚本、图标与各插件独立 tests/）
  skills/                20 个独立技能、参考资料与脚本
  connectors/            32 个 MCP 连接器清单与图标
  wrappers/              2,215 个 Nextflow module、subworkflow 与 workflow 适配器
mcp-servers/             15 个自建只读生物医学与组学 MCP 服务及 HTTPS 网关
data-pipelines/          Omics Sniffer 与 Pharmacogenomics 的离线 Parquet 快照构建流水线
docs/
  contracts/             Phi 包、技能与 wrapper 契约参考快照
  design/                内容分发、运行环境与 wrapper 架构设计
  decisions/             已记录的分发决策
  roadmap/               内容分发实施计划参考
SOURCE.json              导入来源、版本、范围与排除项记录
```

## 自建组学 MCP 服务

`mcp-servers/` 包含 15 个自建只读生物医学与组学 MCP 服务（转录组与单细胞、癌症组学、表观基因组、蛋白质组、代谢组、药物基因组、统一文献、PubMed、bioRxiv/medRxiv、Clinical Trials、临床变异、蛋白质结构、基因与通路、药物化学，以及跨源公开组学检索引擎 Omics Sniffer）。

全部 15 个服务的公开 HTTPS 网关路径位于 `https://phi.omicsagent.cn/{transcriptomics,cancer,epigenomics,proteomics,metabolomics,pharmacogenomics,literature,pubmed,biorxiv,clinical-trials,variants,structures,pathways,chemistry,omics-sniffer}/mcp`，并在 `resources/connectors/` 配齐对应连接器清单。Omics Sniffer 与药物基因组服务均严格遵循代码与数据分离设计，读取 `data-pipelines/omics-sniffer` 与 `data-pipelines/pharmacogenomics` 产出的只读 Parquet 快照。本地 stdio/HTTP、Docker 联合编排与自动同步步骤见 [mcp-servers/README.md](mcp-servers/README.md) 与 [data-pipelines/omics-sniffer/README.md](data-pipelines/omics-sniffer/README.md)。

## 与 Phi 主程序的关系

- **主程序仓库**：[dxsbiocc/phi](https://github.com/dxsbiocc/phi)
- **官方网站**：[phi.omicsagent.cn](https://phi.omicsagent.cn)
- **官方软件源 API**：`https://phi.omicsagent.cn/api/registry/`（[index.json](https://phi.omicsagent.cn/api/registry/index.json)）

在 Phi 客户端浏览目录时会获取注册表索引、图标与连接器元数据；安装时才下载经 `sha256` 校验的归档包与必要依赖，并部署至 `~/.phi` 受管理路径。核心运行时、安装器、校验器、官方共享环境、应用级色板及桌面端界面保留在 Phi 主仓库中。构建、校验与安装路径见 [docs/publishing.md](docs/publishing.md)，导入溯源见 [SOURCE.json](SOURCE.json)。

## 分发边界与第三方内容许可

- **分发边界**：本仓库仅保存 skill、connector、插件、wrapper 及各自必需的资源；应用级 `resources/palettes/` 与核心 `resources/runtime/` 不在分发范围内。边界校验命令：`node --test tests/content-boundaries.test.mjs`。
- **差异表达 Wrapper**：旧本地镜像目录已移除，依赖迁移说明见 [差异表达依赖](resources/wrappers/modules/local/differential-expression/README.md)。
- **排除项**：`resources/plugins/office/` 暂未公开分发，因其包含的 `skills/xlsx/LICENSE.txt` 与 `skills/pptx/LICENSE.txt` 存在限制复制与第三方分发的专有许可声明（`skills/pdf/LICENSE.txt` 为 Apache 2.0）；`resources/skills/create-wrapper/` 作为引擎内置创作技能保留在 Phi 主仓库。
- **许可声明**：本项目原创内容采用 [MIT 许可证](LICENSE)。导入的上游第三方内容（如 nf-core 模块及科研绘图插件中的第三方配色目录，见 [NOTICE.md](resources/plugins/visualization/skills/omics-visualization/references/palettes/NOTICE.md)）仍遵循各自原有许可与 [SOURCE.json](SOURCE.json) 记录的来源。

## 内容约定与契约验证

- 包清单遵循 [Package contract](docs/contracts/package.md)；独立 skill 位于 `resources/skills/<name>/SKILL.md`，遵循 [Skill contract](docs/contracts/skill.md) 且目录名与 frontmatter `name` 一致。
- Wrapper 需完整保留 include 目标、辅助文件与测试数据，避免仅复制适配器导致依赖缺失。
- 包内默认 `icon.svg`、`icon.png`、`icon.webp`, `icon.jpg` 或 `icon.jpeg` 随内容一同分发，详见 [docs/content-icons.md](docs/content-icons.md)。
- 禁止提交密钥、账户凭据、已安装环境目录或 Nextflow 运行产物。
- 契约与可移植性验证：

```bash
node --test tests/contracts.test.mjs tests/skills.test.mjs tests/plugin-portability.test.mjs tests/content-boundaries.test.mjs
```

初始快照校验记录见 [VALIDATION.md](VALIDATION.md)。
