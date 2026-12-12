# Phi Packages 生态对标与第一性原理架构升级方案

日期：2026-12-11（收官更新：2026-12-12）  
状态：本仓库 Phase 1–4 已全部实施完成（P2 主程序引擎侧 Hooks/Sidecar 已输出 ADR 草案）；已通过 PR #39 以 squash 方式合入 `main`（`8c0ec971`），squash 前的 11 条细分提交由附注 tag `phase1-4-pre-squash`（`750447f6`）存档  
对标仓库：`google-deepmind/science-skills`（v1.4.0）、`wu-yc/LabClaw`（LabOS/OpenClaw 生态）  
前置关联：[插件性能优化与科学严谨性演进计划](plugin-performance-optimization-plan.zh-CN.md)（阶段一至四已完成）、[Phi 环境架构升级方案](env-architecture-plan.zh-CN.md)（`uv` + `phi-r` + `phi:base@1` 实施中）

---

## 1. 第一性原理：剥离表象后的四条底层物理约束

对比 `google-deepmind/science-skills`、`wu-yc/LabClaw` 与 `phi-packages` 现有代码基座后，跳过“堆砌 Skill 数量”或“照搬特定运行时”的表面差异，回归科研 Agent 基础设施的四条底层物理与信息论约束：

1. **信息密度与上下文预算守恒（Context & Token Economics）**  
   LLM 的有效推理质量随无关载荷增长呈超线性衰减。向模型注入的每一个字节（Tool Schema、MCP 原始响应 JSON、stdout 日志）都必须最大化信息熵/Token 比。`science-skills` 通过 `--fields` 投影、`--count-total` 预检和文件落盘把单次查询载荷压缩 90%+，而 `LabClaw` 堆叠 240 个重叠 Skill 反过来造成了严重的触发冲突与上下文稀释。
2. **端到端执行延迟与资源消耗分解（Execution Efficiency）**  
   一次科研 Agent 交互的总耗时由四项构成：
   $$T_{\text{e2e}} = N_{\text{turns}} \cdot T_{\text{LLM}}(C_{\text{schema}} + C_{\text{out}}) + T_{\text{validate/serde}} + T_{\text{net/io}} + T_{\text{compute}}$$
   审计 `mcp-servers/runtime/src/` 实际代码发现多处可量化优化点：
   - **三重 Zod 重复校验**：单次分页调用中，每条实体先在 `page.ts` 执行 `EntitySchema.parse()`，组装分页时在 `makePage()` 再执行 `PageSchema.parse()`，返回时在 `mcp.ts` 的 `toolResult()` 又执行 `ToolResultSchema.safeParse()`。
   - **纯磁盘缓存无热层**：`UpstreamClient` 每次命中缓存均触发磁盘读取与 `JSON.parse()`，无进程内热 LRU，且 `sweepCache()` 串行 `stat`/`rm` 遍历 256 个桶。
   - **时间与并发控制缺口**：`pace()` 使用易受系统时钟回拨影响的 `Date.now()` 且仅限单进程内存；重试退避（`200 * 2 ** attempt`）缺少随机抖动（Jitter），高并发子智能体下易引发惊群；缺少 Per-Host 熔断器，上游宕机时单次调用仍会硬等 `timeout × (retries + 1)`（默认长达 90 秒）。
3. **功能稳定性来自确定性机制，而非模型自觉（Deterministic Stability）**  
   凡是能用代码、锁文件、Schema 或进程契约强制保证的不变量（凭据不进对话历史、物种/基因组版本不静默猜测、硬件资源不超配导致 OOM、并发请求不击穿 API 限额、产物哈希自动留痕），绝不能只靠 `SKILL.md` 中的自然语言提醒。
4. **复用正交性与零摩擦触达（Composability & Discoverability）**  
   在保持 `phi-packages` 现有核心优势（Ed25519 签名注册表、平台锁文件、`phi.scripts` 强类型工具、15 个自研组学 MCP 服务与 DuckDB/Parquet 管道、`research-provenance` 溯源）绝不倒退的前提下，补齐轻量工作流蒸馏、典型多插件工作流叙事与跨生态标准互操作。

> **与既有规划的边界**：本方案不重复建设已完成项（如 `prov_verify_lineage`、`stat_grim_pcheck`、`*_run_chain`、`networkHosts`、`catalog-graph.json`）及进行中的环境架构改造（`uv` + `phi-r` + `phi:base@1`），聚焦**尚未覆盖的增量高价值升级**。

---

## 2. 六大升级方向与工程实现细节

### 方向一：MCP Runtime 执行效率与容错稳定性加固

**目标范围**：`mcp-servers/runtime/src/{http.ts,page.ts,mcp.ts,config.ts}` 及 15 个组学 MCP 服务。

#### 1.1 消除三重 Zod 校验，降低序列化 CPU 开销
- **现状问题**：`page.ts` 中 `gene()`/`publication()`/`dataset()` 等工厂函数逐行调用 `Schema.parse()`；`makePage()` 对整个 `items` 数组再次 `PageSchema.parse()`；`mcp.ts` 的 `toolResult()` 对整包再次 `ToolResultSchema.safeParse()`。50 条记录的单页请求实际执行 150+ 次 Schema 校验。
- **实现细节**：
  - 在 `page.ts` 引入模块内不可伪造的 `WeakSet<object>` 标记集合（`VALIDATED_RESULTS`）。
  - 实体工厂继续校验单条字段以保证 `safeMap()` 的单行容错隔离能力；`makePage()` 仅校验分页外层元数据（`offset`/`limit`/`total`/`source`/`usage`），不再重复递归校验已由实体工厂产出的 `items`，并将最终 `Page` 对象加入 `VALIDATED_RESULTS`。
  - `toolResult()` 优先检查 `VALIDATED_RESULTS.has(result)`，命中则跳过 `ToolResultSchema.safeParse()` 直接序列化；未命中（如测试 mock 或外部自定义构造）仍走完整 `safeParse()` 兜底。
- **稳定性保障**：保留外部输入的完整防御性校验；单测覆盖“工厂构造快速路径”与“非法手写对象兜底拦截”双路径。

#### 1.2 分层缓存与有界并发清扫
- **现状问题**：高频重复实体查询（如同一会话反复查 `TP53`、`ENSG00000141510`）每次都读盘 + `JSON.parse()`；`sweepCache()` 串行扫描文件且无防重入锁。
- **实现细节**：
  - 在 `UpstreamClient` 增加轻量 **In-Memory LRU 缓存**（默认上限 `PHI_OMICS_MEM_CACHE_ENTRIES=256`、`PHI_OMICS_MEM_CACHE_MAX_BYTES=16MB`，按字节估算驱逐，避免大响应占满堆内存）。查询顺序：`Memory LRU → Disk Cache → inFlight 去重 → Upstream Fetch`。
  - 为 `sweepCache()` 增加进程内 `sweeping` 布尔互斥锁防止并发重入，使用固定并发度（如 8）的批处理执行 `stat`/`rm`，降低磁盘 I/O 长尾抖动。
  - **不可变性防御**：Memory LRU 命中返回时，对于高频只读消费端保持对象只读约定（或在开发/测试态 `Object.freeze` 浅层保护），防止某个工具原地修改缓存对象污染后续请求。

#### 1.3 单调时钟限流、Per-Host 配额、Full-Jitter 退避与熔断器
- **现状问题**：`pace()` 依赖 `Date.now()`；全局单一 `rateLimitRps=4` 无法区分 NCBI（无 Key 3 rps / 有 Key 10 rps）、Semantic Scholar、ChEMBL 等不同上游限额；重试退避无抖动；无上游故障熔断。
- **实现细节**：
  - **单调时钟与 Per-Host 限流表**：将 `pace()` 计时切换为 `performance.now()`；在 `RuntimeConfig` 中增加 `hostRateLimits: Record<string, number>` 默认映射（如 `eutils.ncbi.nlm.nih.gov`: 有 `NCBI_API_KEY` 为 `9`、无 Key 为 `2.8`；`api.semanticscholar.org`: `1`；`alphafold.ebi.ac.uk`: `1`；其余回退 `PHI_OMICS_RATE_LIMIT_RPS`）。
  - **Full-Jitter 指数退避**：重试等待改为 `Math.max(wait, Math.random() * Math.min(10_000, 250 * 2 ** attempt))`，彻底消除多子智能体同时重试引发的同步惊群。
  - **轻量 Per-Host 熔断器（Circuit Breaker）**：每个 host 维护 `Closed / Open / Half-Open` 状态机（连续 5 次可重试失败或超时进入 `Open` 态 30 秒，期间直接快速失败返回 `retryable: true, code: "unavailable"` 并附带剩余冷却秒数；冷却期满放行 1 个探测请求进入 `Half-Open`）。防止上游数据库宕机时把 Agent 主循环卡死 90 秒。
  - **跨进程文件租约限流（本地多 stdio 场景）**：在 `cacheDir/.ratelimit/<host-hash>.slot` 使用轻量原子锁/时间戳协调同一台机器上并发启动的多个 stdio MCP 进程（如多子智能体同时调 PubMed），确保合计 QPS 不超上游红线；锁获取超时（>2s）优雅降级为本地 `pace()`，避免死锁。

#### 1.4 响应上下文预算控制（`fields` 投影 + `count_only` + 字节软上限）
- **现状问题**：ClinicalTrials、ENCODE、GDC 等工具返回整条记录时单页可达数十 KB，极易迅速耗尽模型上下文窗口；且模型难以区分“命中总数就是 20”还是“被默认 `limit=20` 截断”。
- **实现细节**：
  - 在共享分页元数据 `Page.page` 增加增量可选字段 `truncated: boolean`（`total != null ? offset + returned < total : returned === limit`），彻底消除静默截断误判。
  - 在高载荷检索工具（`ctgov_search_studies`、`encode_search_experiments`、`gdc_search_cases`、`search_omics_datasets`、`search_publications`）统一支持可选参数 `count_only?: boolean`（仅返回 `total` 与空 `items`，零冗余传输）和 `fields?: string[]`（白名单字段投影，在服务端即裁剪无关嵌套键）。
  - 在 `mcp.ts` 的 `toolResult()` 增加响应字节软预算（`PHI_OMICS_MAX_TOOL_OUTPUT_BYTES`，默认 `64_000` 字节）：超过阈值时自动裁剪 `items` 尾部并精确回调 `page.returned`、`page.next_offset` 与 `page.truncated = true`，同时在 `source_extra.budget_clipped = true` 中显式告知模型翻页或缩小 `fields`。
  - **可操作 4xx 错误与日志脱敏**：保留上游 4xx 响应体中的有效报错字段（如非法参数名、枚举值提示）至 600 字符供模型自纠错，但强制先过统一脱敏正则（剥离 `api_key`/`token`/`Authorization`/`Bearer`）。

---

### 方向二：零泄露凭据协议与第三方数据许可合规

**目标范围**：新增 `resources/skills/credentials/`、`mcp-servers/runtime/src/redact.ts`、`tests/content-boundaries.test.mjs`。

#### 2.1 标准化 `credentials` 零泄露凭据技能（借鉴 `science-skills`）
- **核心约束**：API Key 绝不允许出现在用户聊天文本、LLM 上下文、CLI 命令行参数或审计日志中。
- **协议流**：
  1. **静默退出码检测**：仅允许执行 `grep -sq "^<VAR_NAME>=" ~/.phi/.env`（或项目 `.env`），只读取 `0`/`1` 退出码，严禁执行 `cat`、`head`、`echo $KEY` 或读取 `.env` 文件内容。
  2. **隐藏终端录入**：若缺失，停止执行并输出一条用户可在本地终端直接运行的隐藏输入命令（macOS/Linux 使用 `read -s`，Windows PowerShell 使用 `Read-Host -AsSecureString`），将凭据直接追加至 `~/.phi/.env` 并设权限 `chmod 600`。
  3. **脚本内加载**：所有需要外部 API Key 的脚本工具通过内部加载 `~/.phi/.env` 读取环境变量，不通过 `--api-key` CLI 参数透传（避免出现在 `ps aux` 与命令历史中）。

#### 2.2 统一敏感信息脱敏器与 CI 静态扫描
- 在 `mcp-servers/runtime` 与 Python 共享辅助层提供统一脱敏函数，覆盖 `*KEY*`、`*TOKEN*`、`*SECRET*`、`*PASS*`、`Bearer ...`、`x-api-key` 等模式，在写入 `stderr` 日志和错误返回前强制过滤。
- 在 `tests/content-boundaries.test.mjs` 新增规则：扫描所有 `SKILL.md` 与 `scripts/`，禁止引导用户把密钥粘贴到对话中或把密钥拼入 shell 命令参数。

#### 2.3 受限第三方数据库的首次使用条款留痕
- 针对 KEGG、COSMIC、ClinPGx、STRING 等存在学术/非商用条款限制的数据库，在 `SOURCE.json` 与 MCP `usage_terms` 基础上，为相关技能增加轻量工作区首次提醒机制（检查 `.phi/licenses/<source>.txt`，首次使用时向用户展示条款链接并写入时间戳），兼顾学术合规与后续静默免打扰。

---

### 方向三：微粒度防幻觉护栏与计算资源预检

**目标范围**：新增 `resources/skills/compute-preflight/`、各核心插件 `SKILL.md` 与 `scripts/`。

#### 3.1 零依赖硬件与资源预检技能 `compute-preflight`（借鉴 `LabClaw` `get-available-resources`）
- **痛点**：单细胞大矩阵整合、宏基因组分析、Nextflow 本地流程极易因线程超配或内存估算不足中途被系统 OOM Kill，造成漫长重跑。
- **实现细节**：
  - 归属 `phi:python@1`（与 `resources/skills/` 下独立技能统一运行时环境保持一致，纯 Python 标准库实现，零额外依赖，执行耗时 < 50ms，跨 macOS / Linux / Windows）。
  - 确定性脚本工具 `sys_check_resources`（`approval: read`，带输出 JSON Schema）：探测物理/逻辑 CPU 核数、当前可用内存（macOS 读 `vm_stat` + `sysctl`，Linux 读 `/proc/meminfo`，Windows 读 `GlobalMemoryStatusEx`）、工作目录所在分区剩余磁盘空间、GPU/MPS 可用性与显存，并结合任务档位（`light`/`medium`/`heavy`）直接输出推荐参数：`recommended_threads`、`max_memory_gb`、`disk_headroom_ok`、`risk_warnings`。
  - 在 `launch-workflow`、`single-cell`、`metagenomics`、`spatial-transcriptomics` 的 `SKILL.md` 入口增加前置规则：处理大文件（如 `.h5ad`/`.rds` > 500MB 或 FASTQ 目录 > 5GB）前先调用 `sys_check_resources`，按实际余量自动设置并发度与内存上限。

#### 3.2 反隐含假设硬门禁（借鉴 `science-skills`）
- **物种与参考基因组禁猜规则**：在 `gene-pathway`、`clinical-variants`、`single-cell`、`bulk-rna-seq`、`chromatin-profiling` 等技能的 `SKILL.md` 与脚本入参校验中，禁止在输入文件头未携带元数据且用户未声明时静默默认 `Homo sapiens (9606)` 或 `GRCh38`；缺失时明确要求向用户确认或从输入文件头（如 BAM/VCF header、`AnnData.uns`）确定性提取。
- **多子命令技能“先读参考文档再调用”门禁**：对工具数较多或参数组合复杂的插件技能（如 `visualization`、`single-cell`、`drug-discovery`），在 `SKILL.md` 目录区显式声明“严禁仅凭工具名或参数名猜测枚举值，调用前必须先读取对应子域的 `references/*.md`”，减少因参数拼写错误引起的无效往返轮次。

---

### 方向四：`skill-creator` 彻底 Phi 原生化与对话工作流蒸馏

**目标范围**：`resources/skills/skill-creator/`。

- **清理历史残留**：移除 `resources/skills/skill-creator/SKILL.md` 中残留的 `Claude.ai-specific instructions`、`Cowork-Specific Instructions`、`claude -p` 与 `.skill` 打包路径，全面对齐 `docs/contracts/skill.md`（1.2.0）、`docs/contracts/package.md`（1.4.0）、`phi:base@1` 与 `node --test tests/skills.test.mjs`。
- **吸收 `science-skills/workflow_skill_creator` 的四阶段蒸馏模式**：
  1. **阶段 1（工作流复盘与 4 轮澄清）**：支持直接从当前已完成科研会话中提炼可复用工作流，确认输入输出、严格步骤 vs 灵活步骤、错误处理边界、限流与外发域名（`phi.networkHosts`）。
  2. **阶段 2（强复用检查 — Rule 1）**：自动检索 `docs/catalog-graph.json` 与已安装插件/MCP，凡已有 `phi.scripts`、MCP 工具或 Nextflow Wrapper 覆盖的步骤**强制引用现有能力，严禁重复编写胶水脚本**。
  3. **阶段 3（确定性脚手架生成）**：按规范生成 `phi-package.yaml`、`SKILL.md`、`scripts/`（若含脚本则自动带 `schemas/` 输出契约、无静默截断参数、标准错误码）、`references/`，并自动运行 `validateSkill()` 与边界检查。
  4. **阶段 4（评测闭环保留）**：保留原有定性/定量 eval 与触发描述优化能力，但脚本调用切换为 Phi 自身运行时与 `tests/` 校验体系。

---

### 方向五：高价值科研能力靶向补齐（克制扩充，严控重叠）

汲取 `LabClaw` 的教训——**绝不盲目扩充 200+ 重复的纯 Prompt Skill**，只针对 `phi-packages` 现有 24 个插件中的明确科研短板，按确定性脚本/MCP 标准精准补齐：

| 补齐领域 | 来源启发 | 落位位置 | 价值与边界 |
| --- | --- | --- | --- |
| **非编码变异调控与增强子解析** | `science-skills`（AlphaGenome、ENCODE cCRE、JASPAR、UCSC phyloP） | 扩展 `mcp-servers/epigenomics` + `clinical-germline` / `statistical-genetics` | 补齐 90%+ 非编码 GWAS 风险位点的调控机制解释链路（剪切、染色质开放性、TF 结合位点、保守性），并内置“仅限分子机制解读、严禁直接输出临床诊断”安全护栏 |
| **3D 结构同源检索（Foldseek）** | `science-skills`（`foldseek_structural_search`） | 扩展 `resources/plugins/protein-design` 或 `mcp-servers/protein-structure` | 解决序列一致性 < 25%“暮光区”蛋白 BLAST 失效问题；强制输入 `.pdb`/`.cif` 门禁与 9 大官方数据库白名单校验 |
| **干湿实验与 ELN 标准桥接** | `LabClaw`（`labos/`：PyLabRobot、Opentrons、protocols.io） | 扩展现有 `resources/skills/lab-automation` 与 `wetlab-assay` | 仅在用户明确需要液体工作站协议或标准 SOP 导出时激活，不引入重型硬件驱动依赖，保持纯协议生成与仿真校验 |

---

### 方向六：工作流导向的生态展示与下一代 Phi 运行时协同

#### 6.1 `README.md` 升级与 Agent Skills 跨生态导流
- 在 `README.md` 与 `README.en.md` 顶部增加两张高辨识度视图（借鉴 `LabClaw` 的低门槛叙事）：
  1. **分领域能力总览表**：按单细胞/空间、癌症与临床遗传、药物发现与药基因组、多组学/表观、文献与科研写作、Nextflow 上游 6 大领域聚合展示插件 + MCP + Wrapper 对应关系。
  2. **端到端跨插件代表工作流矩阵**：例如“非编码 GWAS 变异解析”、“单细胞免疫亚群 → 药物重定位”、“临床队列分析 → 科研绘图 → 溯源审计与 FAIR 归档”，让科研用户 10 秒看懂 `phi-packages` 的协同威力。
- 发挥 `skill.md` 将专有字段收口在 `phi:` 命名空间的架构红利：提供一个轻量构建脚本，将不依赖重型环境的精选独立技能（如 `research-provenance`、`statistical-review`、`credentials`、`compute-preflight`）导出为符合标准 Agent Skills 规范的独立包，支持外部开发者试用并自然回流至 Phi 桌面端。

#### 6.2 面向 Phi 主程序的中长期契约预研（P2，不阻塞当前仓库）
1. **`PostToolUse` 自动溯源钩子（借鉴 Antigravity `hooks.json`）**  
   将 `research-provenance` 从“依赖模型主动调用写入 `research_ledger.json`”升级为运行时自动拦截：每次 `skill_run` / 脚本工具执行完毕后，由引擎自动脱敏命令行、记录脚本 SHA-256 与输入/输出文件哈希并追加至 `.phi/audit_lineage.jsonl`，从根本上消灭模型遗忘记录导致的溯源断链。
2. **重型交互视图 `Sidecar` 协议（借鉴 Antigravity `sidecar.json`）**  
   针对 3D 蛋白结构（PDBe Mol*）与交互式单细胞/空间图谱，将渲染状态与大矩阵托管在独立旁路视图进程中，Agent 仅通过轻量指令操控高亮/切片并接收几十字节的状态回执，彻底避免大坐标数组污染对话上下文。

---

## 3. 分阶段实施路线图与交付记录

| 阶段 | 核心交付物 | 涉及路径 | 引擎改动 | 实施状态 |
| --- | --- | --- | --- | --- |
| **Phase 1：效率与稳定性底座** | 1. MCP Runtime 去三重 Zod 校验 + 内存 LRU（含深度不可变保护）+ 并发清扫<br>2. 单调时钟 Per-Host 限流 + Full-Jitter + 熔断器 + 跨进程锁<br>3. `truncated` 显式标记 + 响应字节软预算 + 敏感信息脱敏<br>4. 高载荷 MCP 工具支持 `count_only` 与 `fields` 投影 | `mcp-servers/runtime/`、`mcp-servers/schemas/`、5 个高载荷 MCP 服务 | 零改动 | 已完成（`c9a8ba98`） |
| **Phase 2：安全、防幻觉与创作闭环** | 1. 新增 `credentials` 零泄露凭据技能 + TS/Python 同构脱敏 + CI 静态扫描<br>2. 新增 `compute-preflight` 硬件资源预检技能<br>3. 重构 `skill-creator`（彻底 Phi 化 + 4 轮工作流蒸馏 + 强复用）<br>4. 核心插件补齐物种/基因组禁猜门禁、先读 `references/` 规则与受限库条款留痕 | `resources/skills/{credentials,compute-preflight,skill-creator}/`、`resources/lib/phikit/`、核心插件 `SKILL.md`、`tests/content-boundaries.test.mjs` | 零改动 | 已完成（`c2f81ba4`–`026764ff`） |
| **Phase 3：高价值能力补齐与生态展示** | 1. 补齐非编码调控（ENCODE cCRE / UCSC phyloP / JASPAR；AlphaGenome 保留为后续 API 权限扩展项）与 Foldseek 3D 结构检索<br>2. 升级双语 `README.md` 6 大领域能力总览与跨插件代表工作流矩阵<br>3. 输出 `PostToolUse` 自动溯源钩子与 `Sidecar` 协议双语 ADR 草案供 Phi 主程序评审 | `mcp-servers/{epigenomics,protein-structure,runtime}/`、`README*.md`、`docs/decisions/` | 仅 ADR 预研 | 已完成（`d11c61e2`） |
| **Phase 4：ELN 桥接与标准导出** | 1. 扩展 `lab-automation` 补齐零硬件驱动的 `protocols.io` / ELN SOP 与干湿实验交接协议<br>2. 新增零依赖 `scripts/export-agent-skills.mjs` 跨生态标准 Agent Skills 导出工具与单元测试 | `resources/skills/lab-automation/`、`scripts/export-agent-skills.mjs`、`tests/export-agent-skills.test.mjs`、`package.json` | 零改动 | 已完成（`40df93e7`） |

**合入方式与细分历史存档**：Phase 1–4 经 PR #39 以 squash 方式合入 `main`（`8c0ec971`），因此上表「实施状态」中的各阶段提交不再是 `main` 的祖先。squash 前的完整 11 条提交（`962a64dc..750447f6`）保留在附注 tag `phase1-4-pre-squash`（已推送至 `origin`，顶端 tree 与 `8c0ec971` 完全一致）。

```bash
# 拉取 tag 并按细分历史重建分支
git fetch origin tag phase1-4-pre-squash
git switch -c restore-phase1-4 phase1-4-pre-squash

# 只查阅、不建分支
git log --oneline 962a64dc..phase1-4-pre-squash
git show 40df93e7                              # 单条提交的完整补丁
git diff 962a64dc..phase1-4-pre-squash         # 相对合入前 main 的全量改动
```

---

## 4. 风险控制与量化验收标准（KPI）

### 4.1 关键风险与缓解策略
- **风险 1：内存 LRU 缓存引入脏写或内存膨胀**  
  *缓解*：严格按字节上限（16MB）与条目上限（256）双维度驱逐；单测对缓存命中结果执行深度不可变断言，禁止下游工具原地修改返回对象。
- **风险 2：跨进程文件锁在异常退出时残留死锁**  
  *缓解*：采用带 TTL 租约时间戳的原子写入文件而非永久排他锁，超时（>2s）自动降级回本地单进程限流并记录 warn 日志，确保永不阻塞业务请求。
- **风险 3：`fields` 投影或字节预算裁剪破坏既有客户端契约**  
  *缓解*：`fields` 与 `count_only` 全部为可选参数，默认行为完全向后兼容；字节软预算裁剪始终保持合法 `PageSchema` 结构并精确修正 `returned`/`next_offset`/`truncated`。
- **风险 4：新增技能导致触发冲突**  
  *缓解*：严控独立技能增量（仅新增正交基础能力 `credentials` 与 `compute-preflight`），所有领域能力收敛到现有 24 个插件或 MCP 服务中，并经 `tests/skills.test.mjs` 与 `tests/contracts.test.mjs` 回归验证。

### 4.2 量化验收指标（KPI）
1. **执行效率**：
   - MCP Runtime 50 条实体分页的校验与序列化 CPU 耗时下降 **$\ge 50\%$**；
   - 同会话重复实体查询命中内存 LRU 延迟 **$< 1\text{ ms}$**（消除磁盘读取与 `JSON.parse`）；
   - 高载荷接口（ClinicalTrials / ENCODE / GDC）开启 `fields` 投影或 `count_only` 后，回传上下文 Token 体积下降 **$\ge 80\%$**。
2. **功能稳定性与容错**：
   - 上游模拟 5xx/超时故障时，触发 Per-Host 熔断后单次失败响应时间从最长 90s 降至 **$< 5\text{ ms}$**，冷却期满可自动 `Half-Open` 恢复；
   - 并发 4 个本地 stdio MCP 进程请求同一限流 host 时，实际合并 QPS 严格不超过设定上限，429 触发率趋近于 **0**；
   - `compute-preflight` 在 macOS / Linux / Windows 三端单元测试 100% 通过，零外部依赖，执行耗时 **$< 50\text{ ms}$**。
3. **安全性与合规**：
   - 脱敏单元测试覆盖所有 API Key / Bearer Token 注入形态，错误日志与异常回传泄露率为 **0**；
   - `skill-creator` 残留外部平台文案清零，且能端到端蒸馏出直接通过 `validateSkill()` 与 `content-boundaries.test.mjs` 的新技能包。
