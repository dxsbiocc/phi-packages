# Phi Packages 插件性能优化与科学严谨性演进计划

日期：2026-12-05
状态：阶段一至四核心能力已落盘并验收通过（2026-12-05）
依据：[运行时基础设计](../design/phi-runtime-foundation.zh-CN.md)、[插件契约](../contracts/plugin.md)（v1.1.0）、[Skill 契约](../contracts/skill.md)（v1.1.0）、[Agent 契约](../contracts/agent.md)（v1.0.0）、[产物契约](../contracts/artifact.md)（v1.0.0）。
对标范围：2026 年 11 月 GitHub 科研与医学 Agent Skills Top 10（`academic-research-skills`、`scientific-agent-skills`、`OpenClaw-Medical-Skills`、`medical-research-skills`、`bioSkills`、`ClawBio`、`medsci-skills`、`research-agent-skills`、`hcls-agent-skills`、`bioinformatics-agent-skills`）。

## 1. 第一性原理与优化原则

`phi-packages` 在底层确定性（`@EXPLICIT` 锁文件、只读环境前缀、`.phi-artifact.json` 产物侧车、24 个复合插件、15 个组学 MCP 服务与 2208 个 Nextflow Wrapper）上已显著领先于外部纯 Prompt 驱动的 Skill 仓库。本计划严守以下四条原则：

1. **绝不倒退为临场手写脚本**：保持"确定性脚本工具优先、受管只读环境执行"的底线，只吸收外部项目在**状态机门禁、热执行批处理、机械审计检测器、本体数据流图谱**上的工程原语。
2. **三维正交优化目标**：
   - **运行效率**：压缩单次工作流端到端耗时
     $$T_{\text{total}} = N_{\text{turns}} \cdot T_{\text{LLM}}(C_{\text{schema}} + C_{\text{history}}) + \sum_{i=1}^{k} \left(T_{\text{spawn}, i} + T_{\text{serde}, i} + T_{\text{compute}, i}\right)$$
     重点削减重复拉起 R/Python 解释器的冷启动（$T_{\text{spawn}}$）、大对象磁盘反序列化（$T_{\text{serde}}$）及双栈工具 Schema 上下文膨胀（$C_{\text{schema}}$）。
   - **科学严谨性**：遵循"可信度是流水线架构的属性，而非模型权重的属性"，将纯 Markdown 规范下沉为带 JSON Schema 校验与非零退出码阻断的确定性审计脚本，防止多步链路中幻觉误差按 $1 - (1 - \epsilon)^k$ 指数放大。
   - **完整性**：通过 EDAM 本体类型转移图、本地离线临床脱敏门、视觉自检闭环与一键 FAIR 复现归档包，消除上下游之间的无类型断点（Untyped Gap）。
3. **契约平滑演进**：所有新增字段（如 `phi.networkHosts`、`scientificContext` 校验规范）严格遵循 `minor` 增量兼容原则，不破坏现有已安装插件与主程序加载器。
4. **独立可验收**：每个子任务控制在 0.5–3 人日，自带单元测试或契约校验，可单独合并与回退。

## 2. 外部生态对标与取舍矩阵

| 对标仓库 | 吸收的核心工程原语 | 落位到 `phi-packages` | 明确舍弃项 |
| --- | --- | --- | --- |
| `Imbad0202/academic-research-skills` (ARS) | 双重机器诚信门禁（Stage 2.5/4.5）、`Material Passport` 断点续跑重置、三层引文锚点、四源交叉核验、`Sprint Contract` 两阶段盲审、`judgment/execution` 模型分层 | `research-provenance`、`manuscript-review`、`literature-library`、`agents/*.md` | 过度碎片化的 40+ 纯提示词子智能体编排 |
| `Aperivue/medsci-skills` | 93 个确定性审计检测器（统计量反推 $P$ 值、GRIM 检验、49 项 EQUATOR 报告规范覆盖账本 `coverage_ledger`）、本地离线 `/deidentify` 脱敏、配图 Critic Loop | `statistical-review`、`clinical`、`visualization`、`manuscript-review` | 依赖宿主全局环境安装工具 |
| `ClawBio` / `ClawBench` | GIAB / ClinVar 五级约束梯度真值评测、`repro-enforcer` 复现包、`equity-scorer` 祖源分层审计、联网外发域名强声明 | `tests/`、`clinical-germline`、`statistical-genetics`、`skill.md` | 独立 CLI 包装器（Phi 已有原生脚本工具协议） |
| `variomeanalytics/bioinformatics-agent-skills` & `ssinder` 同名库 | 基于 EDAM 本体的跨技能 I/O 状态转移图（`find_path` / `get_transitions`）、标配 `references/troubleshooting.md` 根因手册 | `scripts/` 静态索引构建、各插件 `references/` | 依赖云端托管图谱查询服务 |
| `GPTomics/bioSkills` | 63 类组学高密度方法学负向红线（如 ChIP-Rx spike-in、MeRIP 去重禁忌、BCR 数据驱动阈值） | 各组学插件 `references/analysis-playbook.md` | 归档仓库的纯文本代码片段模式 |
| `aipoch/medical-research-skills` | 研究类型前置识别路由状态锁、领域技能安全审计框架（MedSkillAudit） | `study-design`、`clinical`、`tests/skills.test.mjs` | 扁平化数百个低粒度重复技能 |
| `K-Dense-AI/scientific-agent-skills` & `awslabs/hcls-agent-skills` | 包版本作用域兼容声明（Version-Scoped API）、CDISC SDTM/ADaM 临床标准表导入 | `clinical`、`drug-discovery`、`pharmacogenomics` | 无锁环境下让 Agent 现写现装依赖 |
| `OpenClaw-Medical-Skills` & `KalarisLabs/research-agent-skills` | 临床指南（NICE/NCCN/CPIC/AHA）结构化检索思路 | 规划为独立只读 MCP 连接器 | 869/280+ 扁平堆叠导致的上下文污染与低质门禁 |

## 3. 分阶段演进总览

| 阶段 | 核心目标 | 涉及范围 | 引擎改动 | 预估工期 |
| --- | --- | --- | --- | --- |
| 阶段一 | 打通确定性审计闭环、模型分层与方法学红线 | `research-provenance`、`statistical-review`、`literature-library`、`manuscript-review`、24 个插件 `agents/*.md` | 零改动 | 3–5 天 |
| 阶段二 | 消除重型插件冷启动与双栈工具 Schema 膨胀 | `single-cell`、`bulk-rna-seq`、`spatial-transcriptomics` 等多步插件 | 可选轻量增强 | 1 周 |
| 阶段三 | 普及语义前置门、临床离线脱敏、外发网络审计与 EDAM 本体图谱 | `skill.md` 1.2.0、共享校验库、`clinical`、`clinical-germline`、`statistical-genetics`、`scripts/` | minor 增量 | 1–2 周 |
| 阶段四 | 一键 FAIR 复现归档包、配图自检闭环与真实真值基准榜 | `research-provenance`、`visualization`、`tests/benchmarks/` | 零改动 | 1–2 周 |

## 4. 各阶段实施明细

### 阶段一：确定性审计闭环与模型分层（3–5 天）

将当前依赖模型自觉遵守的科研诚信与审稿规范，下沉为纯 Python 标准库编写的确定性 `read` 级脚本工具，同时利用 `agent.md` 已有字段降低无效推理开销。

| ID | 任务内容 | 主要涉及路径 | 验收标准 | 估时 |
| --- | --- | --- | --- | --- |
| 1.1 | 新增 `prov_verify_lineage` 脚本工具：扫描手稿/报告中的关键效应量（`HR`/`OR`/`log2FC`/`AUC`/$P$/FDR），与项目内 `.phi-artifact.json` 侧车及结果表比对，未命中项标记 `[ORPHAN_NUMBER]`；校验输入文件当前 `sha256` 与侧车是否一致，过期项标记 `[STALE_LINEAGE]` | `resources/skills/research-provenance/` | 单元测试覆盖正常命中、孤儿数字拦截、上游篡改过期拦截三类场景 | 1 天 |
| 1.2 | 新增 `stat_grim_pcheck` 脚本工具：实现 GRIM 均值整数一致性检验，并基于报告的 $t/z/\chi^2/F$ 统计量与自由度独立重算精确 $P$ 值，捕获四舍五入跨 0.05 阈值或方向反置错误 | `resources/skills/statistical-review/` | 单元测试覆盖正确表、GRIM 失败样本、统计量与 $P$ 值矛盾样本 | 1 天 |
| 1.3 | 扩展 `literature-library` 新增 `lit_verify_citations` 工具：对 `.bib`/文稿引文执行 PubMed + Crossref + OpenAlex + arXiv 四源交叉核验（带本地 SQLite 缓存），输出只读 `citation_audit.json`（分级标记 `VERIFIED`/`DOI_MISMATCH`/`PREPRINT_UPGRADED`/`FABRICATED`）并支持三层定位锚点 | `resources/plugins/literature-library/` | 离线 mock 测试通过，不自动篡改用户 `.bib`，命中缓存零网络请求 | 1.5 天 |
| 1.4 | 升级 `manuscript-review` 引入两阶段盲审契约（Sprint Contract）与 `coverage_ledger`：阶段一仅凭研究类型与题目锁定不可篡改的否决红线；阶段二逐项打分并禁止将 `not_assessed` 静默计为 `PASS` | `resources/skills/manuscript-review/` | `validateSkill()` 通过；新增审稿契约模板与样例校验 | 0.5 天 |
| 1.5 | 全量 24 个插件 `agents/*.md` 补齐 `thinkingLevel` 分层（检索/入库/格式转换设为 `low`，统计建模/混杂裁决/临床变异解读设为 `high`）；吸纳 `bioSkills` 关键组学负向红线进入各插件 `analysis-playbook.md` 并标配 `troubleshooting.md` | `resources/plugins/*/agents/*.md`、`references/` | `node --test tests/contracts.test.mjs` 全量通过 | 1 天 |

### 阶段二：消除重型插件冷启动与双栈上下文膨胀（1 周）

解决本地中等参数模型（如 `Qwen3.8-27B`）和长链路组学分析中的两大性能瓶颈：重复拉起 R/Python 解释器的 I/O 开销，以及多路线工具全量常驻导致的上下文稀释。

| ID | 任务内容 | 主要涉及路径 | 验收标准 | 估时 |
| --- | --- | --- | --- | --- |
| 2.1 | 为 `single-cell` 新增单进程内存连续执行入口 `sc_run_chain` / `sc_py_run_chain`：直接复用现有 `assets/fragments/`，按已确认参数在单次 R/Python 进程内顺序执行多步（如 `qc → preprocess → integrate → markers → annotate`），仅在检查点落盘对象并输出汇总 JSON 与全部侧车 | `resources/plugins/single-cell/skills/{seurat,scanpy}-workflow/` | 对比分步调用，端到端耗时降低 $\ge 50\%$；输出对象、统计数值与分步链逐字段等价（测试断言） | 2.5 天 |
| 2.2 | 优化 `single-cell` 双栈路由与上下文挂载策略：收敛工具 Schema 描述长度，评估按输入对象后缀（`.rds` vs `.h5ad`）将入口拆分为轻路由或独立单路挂载，消除每次会话同时注入 29 个双语工具 Schema 的冗余开销 | `resources/plugins/single-cell/`、`docs/decisions/` | 单路会话工具 Schema Token 占比下降 $\ge 45\%$；现有 `test_single_cell_and_literature_plugins.py` 全通过 | 1.5 天 |
| 2.3 | 将 `*_run_chain` 批执行模式推广至 `bulk-rna-seq`、`spatial-transcriptomics` 与 `single-cell-atac` 等重对象读写插件，统一检查点缓存与断点续跑语义 | `resources/plugins/{bulk-rna-seq,spatial-transcriptomics,single-cell-atac}/` | 三个插件新增链式批执行端到端测试并通过 | 2 天 |

### 阶段三：语义前置门、离线临床脱敏与 EDAM 本体图谱（1–2 周）

将 `skill.md` §5.5 预留的 `scientificContext` 真正转化为跨插件强类型保护网，并补齐临床隐私合规与 2208 个 Wrapper 的无缝桥接。

| ID | 任务内容 | 主要涉及路径 | 验收标准 | 估时 |
| --- | --- | --- | --- | --- |
| 3.1 | 编写轻量共享辅助库（Python / R），统一读写并校验 `.phi-artifact.json` 中的 `scientificContext`（`valueSemantics`、`sampleIds`、`donorBySample`、`genomeBuild`、`ancestryGroup`）；在 `bulk-rna-seq`、`single-cell`、`clinical` 等下游工具入口强制前置断言（如禁止对 `log_transformed` 矩阵跑计数分布 DE、检测同一供体多样本伪重复时强制要求指定随机效应/聚类稳健标准误） | `resources/plugins/*/skills/*/scripts/`、`docs/contracts/artifact.md` | 负向用例（量纲错配、伪重复、基因组版本混用）均返回结构化非零错误并给出修复指引 | 2.5 天 |
| 3.2 | 在 `clinical` 插件新增零联网离线脱敏工具 `clin_deidentify`（支持中英文姓名、住院号、身份证/医保号、精确日期随机偏移及交互审查报告），并在 `clin_inspect` / `clin_table1` / `clin_cox` 前增加 PHI 泄露快速扫描门禁；补充 CDISC SDTM/ADaM 标准表导入适配 | `resources/plugins/clinical/` | 离线测试检出全部合成 PHI 字段，零外发网络调用；`test_clinical_plugin.py` 扩展通过 | 2 天 |
| 3.3 | 在 `clinical-germline` 与 `statistical-genetics` 中增加人群祖源一致性审计（借鉴 `ClawBio` `equity-scorer`）：当 gnomAD `grpmax` 过滤或 PRS 权重参考人群与样本推断祖源存在偏差时，在输出 JSON 与报告中强制附加分层风险提示 | `resources/plugins/{clinical-germline,statistical-genetics}/` | 单元测试覆盖匹配祖源与错配祖源两种输出契约 | 1.5 天 |
| 3.4 | `skill.md` 升至 1.2.0（additive）：在 `phi` 块新增可选字段 `networkHosts`（声明脚本可能访问的外发域名与数据粒度）；在 `tests/content-boundaries.test.mjs` 中新增静态扫描，任何含网络调用但未登记 `networkHosts` 的脚本在 CI 中报错 | `docs/contracts/skill.md`、`tests/content-boundaries.test.mjs` | 现有 19 个独立 skill 与 33 个插件内 skill 全部通过边界扫描 | 1 天 |
| 3.5 | 构建期静态生成跨 2208 个 Wrapper 与 24 个插件的 EDAM 类型转移图谱 `catalog-graph.json`（记录 `input_types` → `output_types` 与合法桥接边），替代零散硬编码的 `wrapper_hint`，供主 Agent 与 `find-skills` 直接执行最短路径推荐（`find_path`） | `scripts/build-catalog-graph.mjs`、`resources/skills/find-skills/`、`tests/test_bridging_tools.py` | 图谱自动覆盖全部 24 个插件与核心 Wrapper，可正确推导出 `FASTQ → VCF → MAF → Clonality → Neoantigen` 等多跳路径 | 2.5 天 |

### 阶段四：一键 FAIR 复现归档包、配图自检与真值基准榜（1–2 周）

打通从本地分析到顶刊投稿的最后一公里，并用真实世界金标准持续量化插件性能。

| ID | 任务内容 | 主要涉及路径 | 验收标准 | 估时 |
| --- | --- | --- | --- | --- |
| 4.1 | 在 `research-provenance` 新增 `prov_export_bundle` 工具与 `Passport` 断点续跑协议：一键聚合项目内全部 `.phi-artifact.json`、`research_ledger.json`、关联环境的 `.phi/env.json` 锁摘要、`replay.sh` 重放脚本、49 项 EQUATOR 报告核查表（`STROBE`/`CONSORT`/`TRIPOD+AI`/`ARRIVE`）与 `CITATION.cff`，输出独立 FAIR 归档目录或压缩包；支持新会话仅凭 `research_ledger.json` 零损恢复上下文 | `resources/skills/research-provenance/` | 端到端测试在空会话下可凭归档包验证全部产物哈希并还原执行链路 | 2.5 天 |
| 4.2 | 为 `visualization` 插件与重型插件出图管线增加确定性几何/视觉自检环（Critic Loop）：检查单面板独立导出（`1A`/`1B`）再拼版、低饱和色盲安全色板合规性、输出 DPI（$\ge 300$）、文本裁切与图例溢出边界，异常时自动触发最多 2 轮参数重排 | `resources/plugins/visualization/`、`tests/template-gallery.test.mjs` | 冒烟测试覆盖溢出/低 DPI 拦截与自动修复通过 | 2 天 |
| 4.3 | 在现有 `tests/test_biomni_eval_benchmark.py`（合成快回归）之外，建立独立真实真值基准套件 `tests/benchmarks/phi_bench/`：锚定 GIAB 高置信度变异子集、ClinVar 专家组二星以上变异及公开临床/单细胞标准集，按 `ClawBench` 五级约束梯度（裸模型 → 仅读 SKILL.md → 调用确定性插件工具）定期评测本地 27B 模型与云端模型的准确率与耗时 | `tests/benchmarks/phi_bench/`、`docs/benchmarking.md` | 一条命令产出结构化评测 JSON 与对比表，纳入发版前手工/定期回归流程 | 3 天 |

## 5. 契约增量清单（全部保持 minor additive 兼容）

| 契约文件 | 版本演进 | 增量内容 |
| --- | --- | --- |
| `docs/contracts/skill.md` | `1.1.0` → `1.2.0` | `phi` 块新增可选字段 `networkHosts: [{ host, purpose, dataSent }]` |
| `docs/contracts/artifact.md` | `1.0.0` → `1.1.0` | 明确 `scientificContext` 标准键集（`valueSemantics`、`sampleIds`、`donorBySample`、`genomeBuild`、`ancestryGroup`）与下游断言约定 |
| `docs/contracts/agent.md` | 保持 `1.0.0` | 全面启用既有 `thinkingLevel` 字段实现执行/裁决分层，无需修改 schema |
| `docs/contracts/plugin.md` | 保持 `1.1.0` | 不改目录布局；通过静态构建产物 `catalog-graph.json` 描述跨插件 EDAM 边 |

## 6. 核心量化验收指标（KPI）

1. **运行效率**：`single-cell` 典型 5 步工作流端到端 wall-clock 时间下降 **$\ge 50\%$**；单路会话工具 Schema Token 占用下降 **$\ge 45\%$**。
2. **科学严谨性**：测试集中的人工注入孤儿数字、过期输入哈希、GRIM 冲突、伪造 DOI 与量纲错配拦截率达到 **100%**；`manuscript-review` 消除静默 `not_assessed → PASS` 路径。
3. **完整性与合规**：24 个复合插件与核心 Wrapper 100% 接入 EDAM 类型转移图谱；所有含网络访问的脚本 100% 在 `networkHosts` 声明并通过 CI 边界检查；临床插件支持离线 PHI 脱敏门禁与一键 FAIR 复现包导出。
