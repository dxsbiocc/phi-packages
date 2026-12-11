# Phi Packages 组学插件架构修复方案

日期：2026-12-09
状态：已评审（**§7 环境与平台实施方案以 [Phi 环境架构升级方案](env-architecture-plan.zh-CN.md) 为最新权威定案**：统一采用逻辑基础环境 `phi:base@1`、CI 预打包便携版 R 4.5.3 至 `dl.omicsagent.cn`、用户端根包快速校验、`uv` 内嵌 + `micromamba` 按需双源拉取，并兼容主仓库 `win32-x64` ↔ `win-x64` 平台标识映射）
依据：[插件契约](../contracts/plugin.md) 1.1.0、[Skill 契约](../contracts/skill.md) 1.2.0、[Agent 契约](../contracts/agent.md) 1.0.0、[产物契约](../contracts/artifact.md) 1.1.0、[Package 契约](../contracts/package.md) 1.4.0、[插件性能优化计划](plugin-performance-optimization-plan.zh-CN.md)、[scNotebooks 集成设计](../design/scnotebooks-integration.zh-CN.md)。

本文分三部分：

- **第一部分（§2–§6）**：现有问题的修复。每项给出问题、证据、根因、方案、验收标准与工期。
- **第二部分（§7）**：环境与平台。环境不再由作者手写一个“够用的最小集合”，而是按“方法 → 实现 → 环境 → 平台”从模块声明推导，并在每个支持的平台上验证，包括 Windows。
- **第三部分（§8）**：组学插件的目标形态。**skill 承载分析知识，按“主题 × 技术栈”层级化渐进加载；脚本承载分析模块，一个模块一个功能。**

第一部分的共享运行时库、标准输出信封和测试门禁是后两部分的前提。第二部分的模块清单（`module.yaml`）是第三部分模块规范的一部分，两者共用同一份声明。

---

## 1. 判据

### 1.1 执行效率

一次分析任务的端到端成本：

$$
T_{\text{total}} = N_{\text{turns}} \cdot T_{\text{LLM}}(C_{\text{fixed}} + C_{\text{loaded}} + C_{\text{history}})
 + \sum_{i=1}^{k}\left(T_{\text{approve},i} + T_{\text{spawn},i} + T_{\text{serde},i} + T_{\text{compute},i}\right)
 + T_{\text{install}} + T_{\text{env-build}}
$$

| 项 | 含义 | 本方案的抓手 |
| --- | --- | --- |
| $C_{\text{fixed}}$ | 每轮都在的上下文：主 agent 的委派描述、子 agent 已注册的全部工具 Schema | 描述预算、工具分组按需加载（§6.5、§8.6） |
| $C_{\text{loaded}}$ | 按需读入的知识文档 | 层级化文档，只读当前主题（§8.3） |
| $T_{\text{approve}}$ | `ask` 模式下每次写工具的人工审批 | 链式执行，一次审批多步（§6.2） |
| $T_{\text{spawn}}$、$T_{\text{serde}}$ | 解释器冷启动、大对象读写 | 链式执行；流式哈希（§4.3） |
| $T_{\text{install}}$、$T_{\text{env-build}}$ | 下载包体、首次构建环境 | 包体瘦身（§6.4）、环境去重（§6.1） |

### 1.2 功能完整性

**在每个支持的平台上全新安装插件后，插件声明的每项能力都能端到端跑通，且产物能被引擎接收和展示。** 下列任一情况都算不完整：

- 产物描述文件不符合契约，被引擎丢弃；
- 运行时依赖的代码或 wrapper 没有随包分发，也没有声明依赖；
- 文档声称使用的方法或工具，与实际执行的实现不一致；
- 某个平台上不可用的能力没有显式标出，只能在调用失败时才发现。

### 1.3 推导链

一个分析能力从上到下由四件事决定，每一层只由上一层推出：

```text
方法（L2 文档：该做什么分析、用什么方法）
  → 实现（模块：调用哪个参考实现，或经过对照验证的自研实现）
    → 环境（由模块声明的依赖合成，不手写）
      → 平台（按技术栈后端生成锁；没有二进制的组合自动标为该平台不可用，并给出替代路线）
```

现状是反过来的：先定下一个极小的环境（Python + pandas/numpy/scipy/matplotlib），脚本只能在这个环境里手写方法，文档却按标准工具的名字来描述。§7 把方向扭转过来，并让每一层都可被 CI 机械校验。

---

## 2. 问题总览

| ID | 类别 | 严重度 | 问题 | 前置依赖 |
| --- | --- | --- | --- | --- |
| F-01 | 基础 | 高 | 插件之间没有共享代码的机制，辅助函数被复制并已出现行为漂移 | — |
| B-01 | 完整性 | **阻断** | 10 个插件写出的产物描述文件不符合产物 schema，会被引擎丢弃 | 可独立修，F-01 后收敛 |
| B-02 | 完整性 | 高 | 科学前置门禁库不在任何插件内，运行时不存在 | F-01 |
| B-03 | 效率/稳定 | 高 | 溯源哈希把整个输入文件读入内存，且同一输入重复哈希 | 可独立修，F-01 后收敛 |
| B-04 | 完整性 | 高 | 插件依赖 wrapper 但未声明 `dependsOn` | — |
| B-05 | 完整性 | 中 | 跨插件类型图谱只覆盖 5 个 wrapper，且不随包分发 | B-04 |
| B-06 | 完整性 | 低 | `write_artifact` 只支持 figure/table，契约中的 report/structure/molecule/network 无法产出 | F-01 |
| E-01 | 完整性 | **高** | 方法、实现、环境三者不对齐：文档宣称标准工具，环境里没有，脚本手写了替代实现 | F-01 |
| E-02 | 正确性 | 高 | 约 20 处标准统计方法被手写重实现，没有对照参考实现的数值验证 | E-01 |
| E-03 | 效率 | 高 | 环境手写而非推导；15 个私有环境只有 2 种包组合，被重复构建（原 C-01） | E-01 |
| W-01 | 完整性 | **高** | 平台表不含 Windows；环境后端只有 conda，而 bioconda 没有 `win-64` | 主仓库 |
| W-02 | 完整性/效率 | **高** | Python 环境走 conda，没有利用 PyPI wheel 的 Windows 覆盖与跨平台锁 | W-01 |
| W-03 | 完整性 | **高** | Windows 上没有可锁定的 R/Bioconductor 安装方式 | W-01 |
| W-04 | 完整性 | 高 | Nextflow 不能在 Windows 运行，而差异表达等下游步骤只以 Nextflow wrapper 形式存在 | B-04 |
| W-05 | 完整性 | 中 | 脚本中 85 处文本读写未指定编码，另有路径拼接、软链接、外部命令等不可移植写法 | F-01 |
| W-06 | 质量 | 中 | 没有按平台的构建与测试矩阵 | W-01 |
| C-02 | 效率 | 中 | 链式执行只在 single-cell 落地；多步流程每步一次审批、一次冷启动 | F-01 |
| C-03 | 完整性 | 中 | 22/24 个 agent 未绑定环境，其 `bash` 落到宿主机 | — |
| C-04 | 效率 | 中 | visualization 包体约 80MB，补丁更新全量重下 | — |
| C-05 | 效率 | 中 | 上下文固定开销偏高：主 agent 委派描述约 24KB/轮；single-cell 单会话注册 32 个工具 | §8.6 |
| D-01 | 质量 | 高 | 产物描述文件测试只断言存在，不做 schema 校验 | — |
| D-02 | 质量 | 中 | 契约测试用正则解析 YAML | — |
| K-01 | 架构 | 高 | SKILL.md 结构倒置：工具 Schema 占大头，分析知识薄且散落在工具描述里 | F-01、D-01 |

---

## 3. 基础项

### F-01 共享运行时库 `phikit`

**问题**
每个插件各自维护 `_common.py`/`_common.R`，同名函数被反复复制，且实现已经分叉：

| 函数 | 副本数 | 互不相同的实现数 |
| --- | ---: | ---: |
| `_common.py` 文件 | 22 | — |
| `write_artifact` | 19 | 17 |
| `bh_fdr` | 11 | 7 |
| `fail` | 22 | 10 |
| `emit` | 22 | 7 |

已观察到的漂移：bulk-rna-seq 的 `write_artifact` 接受 `scientific_context` 与字典形式的 `shape`，clinical 的版本两者都不接受。B-01、B-03 这类缺陷因此必须改十几处。

**根因**
插件契约规定只执行插件自身组件，Skill 契约没有“共享库”的位置；作者只能复制。

**方案**
分两步，先做不依赖引擎的版本。

1. **构建期内嵌（本仓库即可完成）**
   - 唯一源码放在 `resources/lib/phikit/`，含 `python/phikit/` 与 `r/phikit.R`。首批内容：`emit`、`fail`、`info`、参数解析、`write_artifact`（流式哈希、`x-scientificContext`、全部 artifact kind）、`bh_fdr`、`read_table`、`setup_matplotlib`、科学前置门禁（由 `scripts/lib/scientific_context_gate.py` 迁入）、标准输出信封（§8.5）。
   - 新增 `scripts/vendor-phikit.mjs`：把库复制到每个用到它的 skill 的 `scripts/_phikit/`，写入 `scripts/_phikit/VERSION`（库版本 + 源码 SHA-256）。
   - 各插件的 `_common.py` 改为从 `_phikit` 重新导出，保留插件特有函数；旧函数名保留一个版本作为别名。
   - `resources/lib/` 本身不是包，不进入注册表；`tests/content-boundaries.test.mjs` 需要允许这个目录。
2. **引擎提供（需 Phi 主仓库配合，后续）**
   `runInEnvironment` 为脚本工具注入 `PYTHONPATH`/`R_LIBS` 指向引擎自带的 `phikit@1`；Package 契约 `requires.coreLibs: [phikit@1]` 声明依赖。完成后删除内嵌副本。

**验收标准**
- `resources/plugins/**/scripts/` 中，`write_artifact`、`bh_fdr`、`emit`、`fail` 的定义只出现在 `_phikit/` 内；其余位置只允许导入或别名。用 AST 扫描测试断言。
- 每个 `_phikit/VERSION` 的哈希等于 `resources/lib/phikit/` 当前源码哈希；不一致时 CI 失败，提示运行 `node scripts/vendor-phikit.mjs`。
- 全部现有插件 Python 测试通过，输出 JSON 与改造前逐字段一致（路径和时间戳归一化后比较）。
- `phikit` 自身单元测试覆盖率不低于 90%（行覆盖）。

**工期** 3 人日（库与内嵌脚本 1.5，23 个插件迁移 1，parity 验证 0.5）。

---

## 4. 正确性修复

### B-01 产物描述文件中的 `scientificContext` 键不合法

**问题**
`artifact.schema.json` 顶层为 `additionalProperties: false`，只放行 `^x-` 前缀。以下 10 个插件的 11 份 `_common.py` 写的是无前缀的 `scientificContext`：crispr（2 份）、bulk-rna-seq、clinical-germline、statistical-genetics、drug-discovery、immunoinformatics、wetlab-assay、pharmacogenomics、molecular-cloning。共有 27 个脚本文件向它传入了 `scientific_context`。

**证据（已复现）**
调用 clinical-germline 的 `write_artifact(..., scientific_context={"genomeBuild": "GRCh38"})`，用仓库 schema 校验：

```
INVALID: 'scientificContext' does not match any of the regexes: '^x-'
```

按产物契约 §3 第 2 步，引擎会把该产物从展示中移除，只在工具结果里留警告。门禁库读取时同时兼容两种键名，掩盖了这个问题。

**方案**
1. 所有 `write_artifact` 统一写 `x-scientificContext`。F-01 完成前先在 11 份文件里直接改，F-01 后由 `phikit` 统一实现。
2. 门禁库读取时继续兼容旧键名一个小版本，读到旧键时在 stderr 打警告。下一个小版本删除兼容。
3. 受影响插件各升 patch 版本，CHANGELOG 注明“修复产物描述不合规导致产物不展示”。

**验收标准**
- 仓库内不再有写入无前缀 `scientificContext` 键的代码（`rg '\["scientificContext"\]' resources` 为空）。
- D-01 的 schema 校验对所有插件测试中产生的描述文件全部通过。
- 新增一条回归测试：带 `scientific_context` 调用 `write_artifact`，结果通过 schema 校验，且门禁库能从中读出 `genomeBuild`。

**工期** 0.5 人日。

### B-02 科学前置门禁未分发

**问题**
`scripts/lib/scientific_context_gate.py` 位于仓库根目录，不是任何插件的组件，不会进入任何包。没有任何插件脚本导入它，只有 `tests/test_stage3_gates_and_graph.py` 使用。性能优化计划把阶段三 3.1 标记为“已落盘”，与运行时事实不符。

**方案**
1. 迁入 `phikit.gates`（F-01）。
2. 在下游入口接入，首批：

   | 插件 | 工具 | 门禁 |
   | --- | --- | --- |
   | bulk-rna-seq | 计数类分析入口（`rna_qc`、交给 DE wrapper 前的检查） | 值语义：拒绝 `log_transformed`/`tpm` 进入计数模型 |
   | single-cell | `sc_pseudobulk`、`sc_py_pseudobulk`、`sc_composition` | 供体伪重复：同一供体多样本时要求随机效应或聚类稳健误差 |
   | clinical-germline、genomics、statistical-genetics | VCF/GWAS 读入工具 | 基因组版本一致性；祖源一致性警告 |
   | clinical | `clin_inspect`、`clin_table1`、`clin_cox` | 未脱敏数据的 PHI 快速扫描 |
3. 门禁失败时输出 `{"error", "code", "fix", "details"}`，退出码非零；警告级写进标准输出信封的 `gates`（§8.5）。
4. 修正性能优化计划中 3.1 的状态描述。

**验收标准**
- 上表每个工具都有一条负向测试（量纲错配、伪重复、版本混用、祖源错配、PHI 泄露），返回结构化错误码，且没有写出任何结果文件。
- 同一组正向输入下，接入门禁前后输出逐字段一致。
- 打包后的插件归档中能找到门禁代码（从 `files.json` 断言）。

**工期** 2 人日。

### B-03 溯源哈希整文件读入内存

**问题**
`write_artifact` 普遍使用 `hashlib.sha256(ip.read_bytes())`（约 30 个文件存在此模式）。对几 GB 的 BAM、FASTQ、h5ad，会造成等量内存峰值；一个工具写 N 个产物时，同一输入被完整重读 N 次。

**方案**
`phikit.provenance.file_sha256(path)`：
- Python 3.11+ 用 `hashlib.file_digest`，否则 1 MiB 分块读取；
- 进程内以 `(realpath, st_size, st_mtime_ns)` 为键缓存；
- 可选的项目级缓存 `.phi/cache/sha256.json`，键同上，命中时不读文件；
- 大于阈值（默认 2 GiB，可用环境变量 `PHI_HASH_MAX_BYTES` 调整）时只记录 `size` 与 `mtime`，并标注 `x-hash: "skipped-large"`，避免一次 QC 调用花几十秒算哈希。R 侧用 `digest::digest(file=)` 或分块 `openssl::sha256(file())`。

**验收标准**
- 对 4 GiB 合成文件调用 `write_artifact` 写 5 个产物：峰值 RSS 增量小于 64 MiB；文件只被完整读取一次（用计数包装的文件对象断言）。
- 哈希值与 `shasum -a 256` 一致。
- 超过阈值时描述文件仍通过 schema 校验。

**工期** 0.5 人日（F-01 之后）。

### B-04 wrapper 依赖未声明

**问题**
genomics、metabolomics、statistical-genetics、methylation、immunoinformatics、single-cell-atac、drug-discovery 等插件的 agent 都使用 `wrapper_search`/`wrapper_run`。bulk-rna-seq 自身环境只有 pandas、numpy、scipy、matplotlib，差异分析依赖 `local/differential-expression` wrapper；single-cell 的 pseudobulk 出口也指向它。24 个插件中没有一个声明 `dependsOn`，全新安装后这些调用会失败。

**方案**
1. 为每个插件梳理“必需 wrapper”和“可选 wrapper”：
   - 必需：缺了它，插件核心流程跑不通（例如 bulk-rna-seq → `local/differential-expression`）。写进 `phi-package.yaml` 的 `dependsOn`，版本用 `^` 范围。
   - 可选：只在部分场景使用（例如 genomics → `nf-core/sarek`）。不写 `dependsOn`，在 skill 的主题矩阵中标为“需另装”，并由 `wrapper_search` 失败时给出安装指引。
2. 新增测试：扫描每个插件 agent 与 skill 中引用的 wrapper id，必须出现在 `dependsOn` 或该 skill 的“可选依赖”清单中。
3. 与 W-04 的关系：`local/differential-expression` 这类单进程下游 wrapper 最终会迁入插件模块。迁移完成前，它作为带平台条件的必需依赖（只在 POSIX 平台）声明；迁移完成后，从 `dependsOn` 中移除。

**验收标准**
- 测试通过：不存在“被引用但既未声明也未标为可选”的 wrapper。
- 在空的 `~/.phi` 上只安装 bulk-rna-seq，安装计划中包含 `local/differential-expression`，并能跑通 计数表 → DE → 富集 的冒烟流程。

**工期** 1.5 人日。

### B-05 跨插件类型图谱覆盖不足且未分发

**问题**
`docs/catalog-graph.json` 有 29 个节点：24 个插件、5 个 wrapper（仓库共 2209 个 wrapper 适配器）。文件位于 `docs/`，没有任何包引用它。性能优化计划 3.5 声称的“覆盖全部 wrapper、支持最短路径”未实现。

**方案**
1. 每个脚本工具和 wrapper 适配器声明 `io: { inputs: [EDAM format/data], outputs: [...] }`。脚本工具放在 §8.6 的工具声明文件中；wrapper 由 `generate-wrappers.py` 从 nf-core `meta.yml` 的 EDAM 注解自动提取。
2. `build-catalog-graph.mjs` 从声明生成图，作为注册表侧载文件 `catalog-graph.json` 发布，并在 `index.json` 中以 `sha256` 引用。
3. `find-skills` 技能读取侧载文件，不再读 `docs/`。

**验收标准**
- 带 EDAM 注解的 nf-core 模块中，至少 95% 进入图谱；24 个插件的每个脚本工具都有节点。
- 测试断言以下路径可求解：`FASTQ → BAM → VCF → MAF`、`10x matrix → h5ad → pseudobulk counts → DE table → enrichment`。
- 注册表构建产物中包含图谱侧载文件，且签名覆盖它。

**工期** 3 人日。

### B-06 产物类型受限

**问题**
各份 `write_artifact` 只接受 `.png/.pdf/.svg/.tsv/.csv`，其余扩展名直接抛错。契约中的 `report`（HTML/Markdown 报告）、`structure`（PDB/mmCIF）、`molecule`（SDF）、`network` 无法产出，protein-design、drug-discovery、各插件 HTML 报告因此只能不登记产物。

**方案**
`phikit.write_artifact` 按扩展名映射全部 6 种 kind：`.html/.md` → report，`.pdb/.cif` → structure，`.sdf/.mol2` → molecule，`.graphml/.gml` → network。

**验收标准**
每种 kind 各一条测试，描述文件通过 schema 校验；mediaType 与契约示例一致。

**工期** 0.5 人日。

---

## 5. 测试门禁

### D-01 产物描述文件统一 schema 校验

**问题** 插件测试大多只断言 `.phi-artifact.json` 存在，只有 metagenomics 做了 schema 校验。B-01 因此长期未被发现。

**方案**
在 `tests/` 下新增公共夹具 `conftest.py`：每个测试结束后扫描其临时目录中的全部 `*.phi-artifact.json`，用 `docs/contracts/artifact.schema.json` 校验，并检查 `file` 字段与文件名一致、被描述的文件存在。

**验收标准** 夹具对所有插件测试生效；故意写一个非法键时，测试失败并指出文件和字段。

**工期** 0.5 人日。

### D-02 契约测试使用真实 YAML 解析

**问题** `tests/contracts.test.mjs` 用正则提取顶层键和标量，无法发现嵌套结构错误，也可能误读块标量。

**方案** 引入 `yaml` 作为 devDependency，按 `plugin.schema.json`、`package.schema.json` 做完整校验；SKILL.md frontmatter 的 `phi` 块按 Skill 契约做结构校验。

**验收标准** 现有内容全部通过；为每类错误（未知顶层键、缺必填字段、`components` 遗漏文件、环境锁缺平台）各准备一个反例目录，测试能逐条报出。

**工期** 1 人日。

---

## 6. 效率修复

### C-01 私有环境去重

已并入 §7 的 E-03：去重不再是单独的合并动作，而是“从模块推导环境”之后的自然结果。

### C-02 链式执行推广与审批合并

**问题**
222 个脚本工具中有 194 个（87%）声明为 `approval: write`。在 `ask` 模式下，5 步流程需要 5 次人工审批，每步还要重新启动解释器、重新读写一次大对象。`run_chain` 只在 single-cell 实现；性能优化计划 2.3（推广到 bulk-rna-seq、spatial-transcriptomics、single-cell-atac）未实现。

**方案**
1. 在 `phikit` 中提供通用链式执行器：读取 skill 的 `assets/steps.json`（或 §8.4 的 `topics.yaml`），按依赖拓扑排序，在同一进程内依次调用模块函数，只在声明的检查点落盘，最后输出一个汇总信封，其中包含每步的子信封。
2. 前提是每个模块的分析逻辑可以作为函数调用，而不是只能作为脚本运行（§8.5 的模块规范）。
3. 按优先级推广：spatial-transcriptomics、single-cell-atac、bulk-rna-seq、metagenomics。
4. 审批：链式工具一次审批覆盖整条链；在审批卡片的参数里列出将执行的步骤和将写出的路径。

**验收标准**
- 4 个插件各有 `<prefix>_run_chain`，其输出与逐步调用逐字段一致（归一化路径和时间戳后）。
- 典型 5 步链的端到端耗时比逐步调用下降不少于 40%（用测试数据集在 CI 机器上测量，记录到 `tests/benchmarks/`）。
- `ask` 模式下一条 5 步链只需 1 次审批。

**工期** 4 人日。

### C-03 agent 的环境绑定

**问题**
24 个 agent 中只有 literature-library 和 visualization 设置了 `environment`。其余 agent 的 `bash`、notebook 调用都在宿主机上执行：一旦模型临时写一段 Python 做补充分析，就会用到宿主机解释器，绕开锁定环境。single-cell 有两个环境，而一个 agent 只能绑定一个，因此无法绑定。

**方案**
1. 单环境插件：agent 设置 `environment: plugin:<name>`（C-01 完成后改为 `phi:sci-python@1`）。
2. 多环境插件（single-cell）：二选一。
   - 推荐（需主仓库配合）：Agent 契约 1.1.0 新增可选字段 `environments: [<ref>…]` 与 `environmentFrom: route`，会话按路线（§8.3 的技术栈选择）绑定对应环境。
   - 过渡：在 agent 正文中禁止用 `bash` 执行分析代码，补充分析只能通过 `notebook_*`（内核已绑定插件环境）或脚本工具完成。
3. Agent 正文统一加一条规则：分析计算只走脚本工具或 notebook，`bash` 只做文件操作。

**验收标准**
- 单环境插件：子 agent 会话中执行 `bash -c 'which python'`，返回插件环境内的路径。
- 契约测试：所有声明了私有环境或共享科学环境的单环境插件，其 agent 都设置了 `environment`。

**工期** 1 人日（不含主仓库改动）。

### C-04 visualization 包体瘦身

**问题**
visualization 包约 80MB，其中 `skills/omics-visualization/scripts/` 约 76MB，主要是 297 张预览 PNG 和 346 个示例 TSV。任何补丁版本都要重新下载全部内容。

**方案**
1. 预览图移出包体：发布为注册表侧载资源 `previews/<template-id>.webp`（压缩到宽 800px），`template_gallery.json` 只引用哈希和路径；需要时由界面按需拉取。
2. 示例数据：每个模板只保留一份最小示例（不超过 200 行）；完整示例另建可选数据包 `viz-examples`（`type: skill`，仅含 `assets/`），按需安装。
3. 包体中不允许出现超过 256KB 的单个文件（例外清单需在测试中显式列出）。

**验收标准**
- visualization 主包归档不超过 8MB。
- `tests/template-gallery.test.mjs` 在无预览图的情况下仍能通过；所有模板用最小示例能渲染成功。
- 单文件大小检查纳入 `content-boundaries.test.mjs`。

**工期** 2 人日。

### C-05 上下文固定开销预算

**问题**
- 主 agent 每轮都要带上 24 段委派描述（`description` + `delegation`），约 24KB；visualization 一段就有约 3.2KB。
- single-cell 子 agent 每次会话会注册两套技术栈的全部 32 个工具（Schema 约 55KB），实际每次只用其中一套。

**方案**
1. 委派描述预算：`description` 不超过 400 字符，`delegation` 不超过 300 字符；只写“负责什么、不负责什么、什么输入交给它”，工具清单不写进描述。
2. 工具描述预算：`description` 不超过 300 字符，只写“做什么、输入什么、输出什么”；“什么时候用、怎么选”移到知识层（§8）。
3. 工具按主题分组、按需加载，见 §8.6。

**验收标准**
- 主 agent 的委派描述总量不超过 12KB（下降约 50%）。
- 新增测试 `tests/context-budget.test.mjs`：对每个插件计算描述与工具 Schema 的字节数，超过预算即失败，并输出各插件明细。

**工期** 1.5 人日（不含 §8.6）。

---

## 7. 环境与平台：从方法推导，按平台验证

### 7.1 现状：三层各说各话

以 bulk-rna-seq 为例，同一项能力在三个地方的说法不一致：

| 层 | 内容 |
| --- | --- |
| 文档 | SKILL.md 提到 DESeq2、edgeR、limma、GSVA、WGCNA、ESTIMATE、tximport、ComBat、decoupler |
| 环境 | `bulk-rna-seq` 只有 python、pandas、numpy、scipy、matplotlib-base，上述工具一个都没有 |
| 脚本 | `combat_adjust`、`_ssgsea_estimate_score` 等为 numpy/scipy 手写；工具描述自称“WGCNA-style”“ESTIMATE-style” |

按 import 审计（AST 提取 Python 导入；R 提取 `library`/`requireNamespace`/`pkg::`，再与锁文件中解析出的包比对），**脚本导入的包基本都在锁文件里**，只有少数缺口：chromatin-profiling 的 `csaw`，seurat 栈的 `SingleR`、`celldex`、`scDblFinder`（可选），scanpy 栈的 `celltypist`（可选）。也就是说，不对齐的方向是**环境限定了实现，实现偏离了文档**，而不是脚本缺包。

文档宣称、而对应插件环境中没有的工具（部分是交给 wrapper 或作为上游输入，需要逐条甄别）：

| 插件 | 文档提到但环境中没有 |
| --- | --- |
| bulk-rna-seq | DESeq2、edgeR、limma、GSVA、WGCNA、ESTIMATE、tximport、ComBat、decoupler |
| mendelian-randomization | TwoSampleMR、MendelianRandomization、PLINK |
| genomics | VEP、ANNOVAR、maftools、PyClone |
| statistical-genetics | MendelianRandomization、REGENIE、LDSC |
| multi-omics | MOFA、mixOmics |
| metagenomics | DADA2、QIIME、ANCOM |
| proteomics | limma、ComBat |
| crispr | MAGeCK |
| immunoinformatics | NetMHCpan、MHCflurry |
| drug-discovery | AutoDock、Vina |
| methylation | EPIC、minfi |

### E-01 方法、实现、环境对齐：模块清单 `module.yaml`

**问题** 三层之间没有任何机器可校验的联系。文档改了方法名，环境和脚本不会报错；环境删了包，文档不会报错。

**根因** 环境是作者手写的输入，而不是从“这个模块用什么实现”推出的结果。

**方案**
每个分析模块旁放一份清单，作为方法、实现、依赖的唯一声明。§8 的模块规范与这里共用同一份文件。

```yaml
# scripts/modules/survival-km/module.yaml
id: survival-km
topic: 02-survival-estimation
stack: python
method:
  name: Kaplan–Meier estimator; log-rank test
  references: ["Kaplan & Meier 1958", "Mantel 1966"]
implementation:
  kind: reference              # reference：调用成熟参考实现；native：自研
  package: lifelines
  api: [lifelines.KaplanMeierFitter, lifelines.statistics.logrank_test]
requires:
  conda: ["lifelines>=0.30"]
  optional: []                 # 可选依赖：缺失时模块降级，并在 gates 中报告
  cli: []                      # 需要的外部命令（如 macs3），解析自环境内
consumes: []                   # 只读取其输出的上游工具（如 VEP 注释后的 VCF），不要求在环境中
```

自研实现必须声明对照验证：

```yaml
implementation:
  kind: native
  reason: Python 栈中没有可用的 WGCNA 实现
  label: WGCNA-style           # 输出与文档中必须带上该标签，不得直接称为 WGCNA
  parity:
    reference: { stack: r, package: WGCNA, call: blockwiseModules }
    fixture: tests/fixtures/coexpression/
    metrics:
      - { name: module_assignment_ARI, min: 0.90 }
      - { name: kME_spearman, min: 0.95 }
```

CI 新增三项机械校验（`tests/module-alignment.test.mjs`，内部调用 Python AST 与 R 解析脚本）：

1. **导入覆盖**：模块代码（含它执行的 fragments）中的每个导入，都在该模块的 `requires.conda` 或 `optional` 中，或属于 `phikit`/标准库。
2. **无死依赖**：环境中的每个直接依赖，都至少被一个模块的 `requires` 引用，或属于基础层（E-03）。
3. **文档宣称一致**：SKILL.md、agent、L2 文档中出现的方法/工具名，必须对应某个模块的 `method.name`、`implementation.package`、`consumes`，或某个已声明依赖的 wrapper；`native` 实现在文档中必须带 `label`。

**验收标准**
- 24 个插件的全部分析模块都有 `module.yaml`；三项校验全部通过。
- 上表中每一条“文档提到但环境中没有”都被归入以下之一：改为参考实现并加入依赖；归入 `consumes`；交给已声明依赖的 wrapper；从文档删除；改为带 `-style` 标签的自研实现。
- 现有缺口 `csaw` 有明确处置；`SingleR`、`celldex`、`scDblFinder`、`celltypist` 声明为 `optional`，缺失时工具输出中有对应的 `warn` 级 gate，而不是静默跳过。

**工期** 4 人日（清单编写 2.5，校验脚本 1，缺口处置 0.5）。

### E-02 手写统计方法的处置

**问题** 以下方法由各插件手写实现，没有与参考实现的数值对照：

| 插件 | 手写实现 | 候选参考实现（可用性以 W-01 的求解结果为准） |
| --- | --- | --- |
| clinical | Kaplan–Meier、log-rank、bootstrap PR-AUC、因果效应估计 | lifelines、scikit-survival、statsmodels；R：survival |
| statistical-genetics | Cox（Breslow） | lifelines；R：survival |
| mendelian-randomization | IVW、加权中位数 | R：MendelianRandomization、TwoSampleMR |
| bulk-rna-seq | ComBat、ESTIMATE 风格打分、WGCNA 风格共表达、预排序 GSEA | inmoose（pyComBat）、gseapy、decoupler；R：sva、fgsea、WGCNA |
| proteomics | ComBat、GSEA、limma 风格调节 t 检验 | 同上；R：limma |
| crispr | DESeq 大小因子、MAGeCK 风格 α-RRA | MAGeCK（命令行） |
| genomics | 癌细胞分数（CCF）估计 | PyClone-VI |
| immunoinformatics | PSSM 预测 IC50 | MHCflurry |
| wetlab-assay | qPCR 扩增效率 | 无公认单一实现，保留自研 |
| 12 个插件 | BH FDR（7 种实现） | statsmodels `multipletests`；R：`p.adjust` |

**根因** 环境被限定为通用科学计算包（E-01），作者只能手写。

**方案** 按三类处理：

1. **基础数学**（BH FDR、大小因子、超几何检验）：统一进 `phikit`，一份实现，测试与 statsmodels / R `p.adjust` 逐值对照（相对误差 < 1e-12）。
2. **有成熟参考实现的标准方法**：改为调用参考实现，依赖写入 `module.yaml`，由 E-03 合成进环境。若参考实现在某平台不可用，该模块在该平台标为不可用并给出替代路线（W-01），**不为了平台覆盖保留手写版本**。
3. **没有可用参考实现**：保留自研，必须满足：`implementation.kind: native`；带 `-style` 标签；有 `parity` 对照测试。对照测试在 CI 的参考环境中运行，参考环境只用于测试，不随插件分发。

**验收标准**
- 第 1 类：所有插件中 BH FDR 只有 `phikit` 一份实现。
- 第 2 类：上表中可用参考实现的方法全部切换；切换前后在固定测试数据上的结果差异记录在 CHANGELOG（例如 KM 曲线逐时间点差 < 1e-8，Cox 系数相对差 < 1e-4）。
- 第 3 类：每个自研模块都有 parity 测试，指标达到 `module.yaml` 中声明的阈值。
- 工具输出信封中增加 `method: { name, implementation, package, version }`，由 `phikit` 从 `module.yaml` 和运行时包版本自动填写。

**工期** 6–8 人日（第 2 类切换为主体，按插件逐个合并）。

### E-03 环境由模块推导，分层复用

**问题**
1. 环境是手写的，无法保证与模块需求一致（E-01）。
2. 15 个私有环境只有 2 种包组合（按锁文件包 URL 集合比较）：

   | 包组合 | 环境 |
   | --- | --- |
   | Python 3.13 + pandas/numpy/scipy/scikit-learn/matplotlib-base（93 个锁定包） | clinical-germline、clinical、crispr、immunoinformatics、mendelian-randomization、methylation、molecular-cloning、multi-omics、pharmacogenomics、proteomics、statistical-genetics、wetlab-assay |
   | Python 3.13 + pandas/numpy/scipy/matplotlib-base（67 个锁定包） | bulk-rna-seq、genomics、metagenomics |

   envId 含插件名，所以它们会被分别构建 15 次。

**方案**
1. **基础层**：由 Phi 主仓库维护两个共享基础环境，保证四个平台都有锁：
   - `phi:sci-python@1`（`uv` 后端，W-02）：Python + pandas、numpy、scipy、scikit-learn、statsmodels、matplotlib；
   - `phi:sci-r@1`（`phi-r` 后端，W-03；Linux 上为 `conda`）：R + CRAN 常用统计与绘图包。
2. **推导**：`scripts/derive-envs.mjs` 按“插件 × 技术栈”收集所有 `module.yaml` 的 `requires`，与基础层求差：
   - 差集为空：插件不声明私有环境，直接绑定基础层；
   - 差集非空：生成 `environments/<stack>/environment.yml`，带 `extends: phi:sci-python@1` 与差集依赖，文件头标注“由 derive-envs 生成，勿手改”。
3. **`extends` 的语义**（Environment 契约 1.4.0，新增）：求解时把基础层的依赖与本环境依赖合并为一个规格，**一起求解为一份锁**，不是在基础 prefix 上叠加 prefix。这样保持“一个环境一个只读 prefix、一份精确锁”的现有模型，同时让基础层的版本钉住只有一处来源。
4. **去重**：`uv` 后端靠全局缓存的硬链接或写时复制，`phi-r` 后端靠共享包存储加目录联接，两者都不依赖引擎改动；仍使用 `conda` 后端的环境（Linux 上的 R），由引擎按锁文件包集合哈希做内容寻址（需主仓库配合）。

**验收标准**
- 所有 `environment.yml` 均由 `derive-envs` 生成；CI 重新生成后与仓库内容无差异。
- 依次安装上表 15 个插件并各调用一次工具，实际构建的环境数不超过 2；磁盘占用较现状下降不少于 85%。
- E-01 的“无死依赖”校验通过。

**工期** 内容侧 2 人日；`extends` 与内容寻址由主仓库排期。

### W-01 平台模型：Windows 原生为主线，按技术栈选择后端

**问题**
1. Environment 契约的平台表只有 `darwin-arm64`、`darwin-x64`、`linux-x64`；`currentPlatform` 遇到 `win32` 直接抛出 `unsupported platform`。
2. Windows 是主要用户平台。WSL2 需要启用虚拟化、额外安装 Linux 发行版、跨文件系统 I/O 慢，不能作为主线。
3. 环境后端只有 conda 一种，“包在不在 bioconda”因此被当成了“包能不能在 Windows 上用”。按来源拆开看（2026-12-09 实测）：

   | 依赖来源 | 在插件环境中的使用 | Windows 原生可得性 |
   | --- | --- | --- |
   | conda-forge 通用包 | 23 个环境中 18 个只用它 | 已 dry-run 求解的 17 个全部能解出 `win-64` |
   | bioconda | 只在 5 个环境中出现（chromatin-profiling、single-cell-seurat、visualization、single-cell-scanpy、single-cell-atac），**全部是下游库**：Bioconductor R 包，以及 harmonypy、scrublet、snapatac2、macs3、pyfaidx、pyvcf3 | bioconda 没有 `win-64` |
   | 上游命令行工具（比对、定量、变异检测等） | 不在任何插件环境中，只在 Nextflow wrapper 中 | 多数没有 Windows 版本 |

**结论：插件做的是下游分析，不需要 bioconda。** bioconda 真正不可替代的只有 wrapper 中的上游工具。插件里由 bioconda 提供的每个包，上游都有自己的官方二进制渠道：

| bioconda 提供的包 | 官方渠道 | Windows 实测 |
| --- | --- | --- |
| Bioconductor R 包 | bioconductor.org 每个 release 发布 Windows 与 macOS 二进制 | 见 W-03：chromatin-profiling、single-cell-seurat、visualization 的依赖闭包中，需要编译的包全部有 Windows 与 macOS arm64 二进制 |
| harmonypy、celltypist 等 Python 包 | PyPI wheel | 有，见 W-02 |
| scrublet | PyPI，依赖 annoy | annoy 在三个平台都没有 wheel；改用 scanpy 内置的 `scanpy.pp.scrublet` |
| snapatac2 | PyPI wheel | 2.10.0 只有 macOS 与 Linux wheel，没有 Windows wheel |

**根因** 平台被视为“conda 锁文件的一个维度”。真正的约束是“该平台有没有预编译二进制”，而每种语言的官方二进制渠道不同，应由对应语言的后端去消费。

**方案**
1. **平台表新增 `win-x64`**（Environment 契约 1.4.0；`host.platforms` 同步放开）。
2. **按技术栈选择后端**，环境规格新增 `backend` 字段：

   | 技术栈 | 后端 | 二进制来源 | 锁 | 平台 |
   | --- | --- | --- | --- | --- |
   | Python | `uv`（W-02） | PyPI wheel、Phi 补洞仓库 | `uv.lock`，一份覆盖全部平台 | 全部 4 个 |
   | R | `phi-r`（W-03，自研安装器，R 解释器由 Phi 部署） | CRAN 日期快照、Bioconductor release 二进制、Phi 补洞仓库 | `r.lock.json`，每个平台一组 URL 与 sha256，包括 R 安装包本身 | `win-x64`、`darwin-arm64`（`darwin-x64` 同法，未验证） |
   | R | `conda`（现有） | conda-forge、bioconda | `locks/<platform>.txt` | `linux-x64` |
   | Nextflow wrapper | 现有（conda 或容器） | bioconda、容器 | 现有 | `linux-x64`、`darwin-*`；**`win-x64` 禁用（W-04）** |

   插件环境禁止使用 bioconda channel（校验器检查）；bioconda 只出现在 wrapper 中。
3. **平台可用性只有两种取值**：`native`，或 `unavailable`（附原因和替代路线）。不引入“Linux 执行宿主”。远程 Linux 主机（运行时基础设计第 8 阶段）是对所有平台一致的独立能力，不参与平台可用性计算；WSL2 不作为支持路径。
4. **锁或不可用记录二选一**：Plugin 契约现在要求“每个平台都有锁”，改为每个环境在每个平台上要么有该后端的锁，要么有自动生成的 `<platform>.unavailable.json`：

   ```json
   { "platform": "win-x64", "modules": ["snapatac2-peaks"], "reason": "no win_amd64 wheel: snapatac2", "alternative": "signac" }
   ```

   该文件由锁生成脚本写出，不手写。
5. **可用性按模块计算**：某平台缺包时，只把**仅被**这些包服务的模块剔除，用其余模块的依赖重新生成该平台的锁；被剔除的模块写入不可用记录。例如 single-cell-atac 在 Windows 上剔除依赖 snapatac2 的模块，并以 Signac 路线替代（Signac 1.17.1 及其 81 个依赖都有 Windows 与 macOS 二进制）。
6. **可用性矩阵进入知识层**：锁生成后产出 `docs/platform-matrix.json`（模块 × 平台 → `native` / `unavailable`），`topics.yaml` 的平台信息由它生成（§8.5.5），L1 矩阵只在不可用的单元格标注替代路线。

可复现性来自锁和逐文件哈希，而不是来自 conda：CRAN、Bioconductor、PyPI 的二进制文件一经发布就不再改动，用 URL + sha256 锁定后，与 conda 包同样确定。

**验收标准**
- 23 个环境在 `win-x64` 上都有对应后端的锁，或有自动生成的不可用记录，并列出被剔除的模块和替代路线。
- 校验器断言：插件环境中不含 bioconda channel 与 `bioconductor-*` conda 包。
- 一台全新的 Windows 机器（普通用户权限，未装 WSL2、Rtools、Python、R，用户名含中文）上，以下三条流程端到端跑通：clinical（Python）、single-cell 的 Seurat 栈（R + Bioconductor）、bulk-rna-seq 的 计数表 → DESeq2 → 富集（R，见 W-04）。
- L1 矩阵中的平台标注与 `platform-matrix.json` 一致（测试断言）。

**工期** 内容侧 2 人日（后端字段、不可用记录、模块级剔除、矩阵生成）；W-02、W-03、W-04 另计。引擎侧（平台表、后端分派）由主仓库排期。

### W-02 Python 后端：uv

**技术栈取舍：Python 为默认，但语言由参考实现决定。** 23 个环境中 18 个已经是纯 Python，Python 作为默认技术栈符合现状。但不能为了统一语言而用 Python 重写只在 R 中有金标准实现的方法，那正是 E-02 要消除的问题。规则：

- **Python**：参考实现在 Python 中存在并被领域接受的主题，例如 scverse 系的单细胞与空间分析、lifelines/scikit-survival 生存分析、statsmodels、RDKit。前后处理、绘图和报告也默认用 Python。
- **R**：金标准只在 R 中的方法，例如 DESeq2、edgeR、limma、Seurat、DiffBind/csaw、minfi、TwoSampleMR/MendelianRandomization、WGCNA、sva、fgsea。Python 移植版只有在通过 parity 对照（E-02 第 3 类）后才能替代。
- 一个插件可以同时有 Python 模块和 R 模块。R 环境只放 R 独有的方法，体积越小，Windows 上的首次安装越快。

**为什么用 uv**
1. **Windows 一等公民**：科学 Python 生态以 PyPI wheel 为主要分发形式，Windows wheel 覆盖率远高于 bioconda 的 `win-64`（bioconda 为 0）。
2. **一份锁覆盖全部平台**：`uv.lock` 是跨平台锁，每个文件都带 sha256，不再需要每个平台单独求解一次。对比：此前用 micromamba 为 17 个环境 dry-run 求解 `win-64`，仅下载 repodata 与求解就用了约 10 分钟。
3. **天然去重**：uv 的全局缓存以硬链接或写时复制（APFS clonefile）装入环境，多个环境共用同一份文件。E-03 的磁盘去重在 Python 栈上不再依赖引擎实现内容寻址。
4. **解释器自带**：uv 管理的 python-build-standalone 解释器可重定位、无需管理员权限，不依赖用户机器上已有的 Python。

**实测**（`uv pip compile --only-binary :all:`，即只接受 wheel、不允许安装时编译）：

| 环境 | win-x64 | darwin-arm64 | linux-x64 | 说明 |
| --- | --- | --- | --- | --- |
| 12 个轻量环境（pandas、numpy、scipy、scikit-learn、matplotlib） | 通过（18 个包） | 通过 | 通过 | |
| drug-discovery（RDKit） | 通过（14） | 通过 | 通过 | |
| single-cell-scanpy（去掉 scrublet） | 通过（95） | 通过（89） | 通过（88） | harmonypy 0.2.0 引入了 torch，需钉住旧版本或评估体积 |
| single-cell-scanpy + celltypist | 通过（67） | 通过 | 通过 | celltypist 原为可选缺口，可直接加入 |
| spatial-transcriptomics（squidpy、spatialdata） | 不通过 | 不通过 | 不通过 | 唯一阻塞是 `docrep` 只有源码包；它是纯 Python，补洞仓库预构建 wheel 即可 |
| single-cell-atac（snapatac2） | 不通过 | 需调整版本约束 | 需调整版本约束 | snapatac2 无 Windows wheel；macOS/Linux 有 wheel，与 scanpy 的组合约束需调整 |

**方案**
1. **规格**：`environments/<id>/pyproject.toml` 由 `derive-envs` 从 `module.yaml` 的 `requires.pypi` 生成，写明 `requires-python`；`[tool.uv] environments` 限定为 4 个支持平台；`no-build = true`，安装时绝不编译。
2. **锁**：`uv.lock` 取代 Python 环境的 `locks/<platform>.txt`；解释器的版本、构建日期以及各平台安装包的 URL 与 sha256 写入同目录的 `python.json`。
3. **安装（宿主执行）**：下载并校验解释器 → 创建 venv → 从 `uv.lock` 导出带哈希、不含索引地址的依赖清单 → `uv pip sync --require-hashes --only-binary :all:` → 置为只读，写入 `phi-env.json`。因为每个文件都由哈希钉住，镜像只是传输通道，可安全替换。镜像配置是必需项：本机实测直连 pypi.org 10 秒只下载了 190KB，清华镜像 4 秒就返回了同一个索引页。
4. **补洞仓库**：两类缺口由 Phi CI 预构建 wheel，发布到一个带签名的 find-links 仓库，并在锁中按哈希引用：只有源码包的纯 Python 包（如 docrep），以及某平台缺 wheel、但构建成本可控的编译包。构建成本高的（如 snapatac2 的 Windows 版需要 Rust 与 HDF5）默认不构建，对应模块按 W-01 标为不可用并给出替代路线。
5. **体积预算**：锁生成时按平台统计下载体积，超出该环境预算时 CI 报告；harmonypy 拉入 torch 这类变化因此在评审时就能看到。
6. **notebook**：ipykernel 从 PyPI 安装，内核规格指向环境内的解释器。

**验收标准**
- 所有 Python 环境都有 `uv.lock` 与 `python.json`，不再有 Python 环境的 conda 锁；CI 运行 `uv lock --check` 无差异。
- 安装过程中没有任何编译步骤（`no-build` 生效，测试断言）。
- Windows 上缓存为空时，首次安装 single-cell-scanpy 环境不超过 3 分钟（镜像可用）；之后再装一个轻量环境不超过 10 秒，且新增磁盘占用不超过 50MB。
- 篡改缓存中任一 wheel 的一个字节后安装失败，并报出哈希不匹配的文件名。
- spatial-transcriptomics 与 single-cell-scanpy 两个环境在全部 4 个平台通过；single-cell-atac 在 Windows 上有不可用记录，替代路线为 Signac。

**工期** 内容侧 3 人日（`derive-envs` 输出 uv 规格、锁生成、补洞仓库 CI）；引擎侧（随应用分发 uv、安装器、镜像配置）由主仓库排期。

### W-03 R 后端：自研锁定二进制安装器 `phi-r`

**问题** Windows 上没有能装 Bioconductor 的锁定环境方案。现有工具各缺一块：

| 工具 | 能做 | 缺什么 |
| --- | --- | --- |
| conda（conda-forge + bioconda） | 锁、只读 prefix | Bioconductor 没有 `win-64` |
| BiocManager / `install.packages` | 安装官方二进制 | 在线解析，没有锁和哈希，结果随时间变化 |
| renv | 锁定版本 | 锁中没有制品哈希；restore 在用户机器上在线解析和下载；需要先有 R 和 renv |
| pak | 锁中带 URL 和 sha256，支持 Bioconductor 和二进制 | 锁要在每个平台本机生成；需要先有 R 和 pak；Linux 上会尝试安装系统依赖 |
| rv（Rust，0.23） | 配置文件 + 锁、SAT 求解、Bioconductor（0.23 起）、全局缓存与硬链接、Windows | 锁只记版本和来源，仓库包不记制品哈希（[A2-ai/rv#232](https://github.com/A2-ai/rv/issues/232) 仍开放）；一个版本用于所有平台，某平台二进制落后时退回源码编译；同步时在线解析 |
| rig（Rust，0.11） | 管理 R 版本；0.11 起三个平台都有免管理员的用户模式 | 只管解释器；用户模式较新，官方标注可能有问题 |

**实测**（R 4.5 + Bioconductor 3.22，CRAN 与 Bioconductor 当前索引；依赖闭包按 Depends/Imports/LinkingTo 计算）：

| 环境 | 依赖闭包 | 含编译代码 | Bioconductor 包 | Windows 缺二进制 | macOS arm64 缺二进制 | 其他 |
| --- | ---: | ---: | ---: | --- | --- | --- |
| chromatin-profiling | 220 | 114 | 51 | 无编译包缺失；GO.db、TxDb.Hsapiens.UCSC.hg19.knownGene 是纯数据源码包 | 同左 | conda 锁中 csaw 只有 darwin-x64/linux-x64，Bioconductor 二进制则覆盖 Windows 与 macOS arm64 |
| single-cell-seurat | 174 | 92 | 14 | 0 | 0 | |
| visualization | 243 | 124 | 6 | 0 | 0 | gghalves 已从 CRAN 下架；8 个 GitHub 包均不含 `src/`，是纯 R 包 |

R 4.6 + Bioconductor 3.24 下 Windows 同样没有缺失，但 macOS arm64 缺 UCSC.utils、txdbmaker，ChIPseeker、rtracklayer 等 6 个包的 Windows 二进制版本落后于源码。新 release 发布初期二进制还没跟上，因此默认钉住上一个稳定 release。

**实测：版本约束**（Windows、R 4.5.2、Bioconductor 3.22 当前索引；根包为 single-cell-seurat、chromatin-profiling 与差异表达的 13 个包；按目标 R 版本过滤候选后，对闭包中 Depends/Imports/LinkingTo 的每条版本约束逐条校验；CRAN 取 P3M 不同日期的 Windows 二进制快照）：

| CRAN 快照 | 闭包 | 违反约束 | 例子 |
| --- | ---: | ---: | --- |
| 2025-06-02（Bioconductor 3.22 发布前） | 260 | 4 | ggtree 要求 ggplot2 >= 4.0.0，快照中是 3.5.2 |
| 2025-11-03（发布后第 4 天） | 263 | 1 | enrichplot 要求 ggtangle >= 0.0.9，快照中是 0.0.7 |
| 2026-12-01 | 235 | 0 | |

另有三点：
- 三个快照都缺 restfulr。它是 rtracklayer 的 Imports，含编译代码；CRAN 官方的 Windows 二进制有它，P3M 的 Windows 二进制索引没有。
- 不按目标 R 版本过滤候选时，Matrix、MASS、survival 等推荐包会选到要求 R >= 4.6 或 4.7 的版本，产生 8～14 条假冲突。
- 同一个 Bioconductor release 配不同日期的 CRAN，闭包大小会在 235 到 263 之间变化。

**结论** “把二进制解压到一起”能用，前提是下面三层都成立。求解器只能处理第一层：

1. **声明的版本约束**。同一个 R 库中每个包只能有一个版本，日期快照中每个包也只有一个候选版本，因此不存在“选哪个版本”的搜索问题：闭包确定后，约束要么全部成立，要么失败。失败时应当换快照日期（实测中 Bioconductor 3.22 配 2025-11-03 的 CRAN 不成立，配 2026-12-01 成立），而不是从 CRAN Archive 挑旧版本拼凑。CRAN 只保证同一时刻的包集合互相兼容，rv 不支持指定任意版本也是这个原因。SAT 求解器只在允许多个候选版本时才有用武之地。
2. **快照对齐与上游可变性**。Bioconductor release 在 6 个月周期内持续发布补丁版本，bioconductor.org 没有日期快照，当前 release 中旧补丁版本的二进制会被替换（上表中 enrichplot 的冲突就来自发布后的补丁）；release 被取代后才冻结。P3M 有 CRAN 日期快照，但个别二进制缺失（restfulr 的 Windows 版、ggiraph 的 macOS arm64 版）；CRAN 官方的二进制完整，但只保留当前版本。没有一个上游同时满足“完整”和“不可变”。因此锁必须记录精确 URL 与 sha256，并优先指向不可变的上游（见下文“制品来源与锁的有效期”），否则上游一更新，锁就失效了。
3. **DESCRIPTION 中没有写出的兼容性**：
   - R minor 版本的 ABI：二进制包 `Built:` 字段中的 R minor 必须与运行时一致；Bioconductor 版本与 R minor 一一对应。
   - 二进制包之间的 C 接口：通过 `R_GetCCallable` 或 `LinkingTo` 编入的接口不受版本约束保护。例如 Matrix 1.6-2 修改 CHOLMOD 接口后，按旧 Matrix 编译的 irlba、SeuratObject 二进制在加载时报 `function 'as_cholmod_sparse' not provided by package 'Matrix'`，而 DESCRIPTION 中的约束全部成立。这类问题只能在目标平台上真正加载、运行才能发现。
   - 推荐包：Matrix、MASS、survival 等随 R 分发，环境可能需要更新的版本。候选必须按目标 R 版本过滤，环境库要排在 R 系统库之前，运行时还要核对实际加载的版本。
   - Suggests：不进入闭包，但分析代码常按条件使用，例如 DESeq2 的 `lfcShrink(type = "apeglm")`、Seurat 使用的 presto 与 glmGamPoi。这些由模块在 `requires.r` 中显式列出。
   - 运行时副作用：basilisk 首次调用时会创建 conda 环境，AnnotationHub、ExperimentHub 会在运行时下载数据。锁中标记这些包，默认禁用或预先缓存。
   - SystemRequirements：Windows 与 macOS 的 CRAN、Bioconductor 二进制已静态链接系统库；Linux 二进制依赖发行版的系统库，所以 Linux 继续使用 `conda` 后端。

三层问题都要在 CI 中解决：第一、二层在生成锁时解决，第三层在各平台真机上验证。用户机器上只按锁物化和校验，不做任何解析。安装部分本身确实简单：Windows 的 `.zip` 和 macOS 的 `.tgz` 二进制包就是装好的包目录；不含编译代码的源码包（注释数据包、纯 R 的 GitHub 包）用 `R CMD INSTALL` 安装，不需要 Rtools。

**实现语言** 按组件的运行位置分别选择：

| 组件 | 运行位置 | 语言 | 理由 |
| --- | --- | --- | --- |
| 解析器与锁生成 | CI（有 R） | R | 版本号比较（`1.0-2` 与 `1.0.10`）、依赖字段解析、仓库优先级、`OS_type` 与 R 版本过滤的权威实现都在 R 的 `tools`、`utils` 中；用 R 实现，就不会与安装时 R 的行为产生语义偏差。本节的实测脚本就是用 R 写的 |
| 平台验证 | CI 的 Windows、macOS 真机 runner | R | 第三层问题只有真正加载和运行才能发现 |
| 安装器 | 用户机器，在 R 存在之前 | TypeScript（宿主的 utility process） | 下载、校验、解压、建联接都是 I/O，Node 的 crypto 和 zlib 是原生实现，瓶颈在网络；与 micromamba、uv 的制品下载共用代码；不新增需要签名和公证的二进制 |
| 独立 CLI（如果需要） | 服务器、无宿主的环境 | Go | 宿主已有 Go 写的 helper，以及现成的交叉编译和签名流水线 |

不用 Rust。Rust 的优势（性能、内存安全、单文件分发）在通用包管理器上成立，uv、rv、rig 都用 Rust 写。但 `phi-r` 刻意不做通用包管理器：求解在 CI 中完成，用户机器只做 I/O 密集的物化，Rust 带来的性能收益可以忽略。代价则是团队要维护第四种语言，并为它单独做交叉编译和 Windows、macOS 签名。如果将来需要通用的 R 包管理器，应该采用 rv 或向它贡献，而不是再写一个。

**改用 rv 的条件**：rv 的锁记录各平台的制品哈希（#232），并且支持只用二进制或按平台锁定不同版本，以及从镜像离线物化。满足这些条件后，评估把安装器换成 rv，像 uv 一样随应用分发。

**方案**
1. **规格**：`environments/<id>/r.yaml` 由 `derive-envs` 从 `module.yaml` 的 `requires.r` 生成：

   ```yaml
   backend: phi-r
   r: "4.5.3"                        # 钉住补丁版本：R 由 Phi 部署，取该 minor 的最新补丁版本，
                                     # 与 CRAN 构建二进制所用的 R 一致（见原型验证中的 built under 警告）
   bioconductor: "3.22"
   cran: p3m@2026-12-01              # 版本基准：Posit Package Manager 日期快照
   packages: [Seurat, SeuratObject, SingleCellExperiment, ComplexHeatmap, ragg]
   suggests: [presto, glmGamPoi]     # 模块代码按条件使用的 Suggests，显式进入闭包
   github:
     - { name: ggcor, repo: yoyobattle/ggcor, ref: 0d60364b, sha256: ca46d9b9... }
   ```

2. **解析器**（CI 运行，`scripts/r-lock.R`，用 R 实现）对每个目标平台分别执行：
   1. 读取 Bioconductor release 与 CRAN 快照的二进制 `PACKAGES` 索引，按目标 R 版本过滤，每个包只保留一个候选；仓库优先级与 `BiocManager::repositories()` 一致。
   2. 沿 Depends、Imports、LinkingTo 以及规格中的 `suggests` 计算闭包。`Priority: base` 的包由 R 提供，不进入锁；推荐包只有在约束要求比 R 自带版本更新时才进入锁。
   3. 逐条校验版本约束。失败时输出冲突链，例如 `enrichplot 1.30.x -> ggtangle (>= 0.0.9)，快照中为 0.0.7`，并在相邻快照中搜索能满足约束的最早日期作为建议。不自动从 Archive 挑选版本。
   4. 下载每个制品，计算 sha256，读取二进制包 DESCRIPTION 的 `Built:` 字段，校验 R minor 与平台。每个制品记录它来自哪一级来源（见下文“制品来源与锁的有效期”）。
   5. 写出 `r.lock.json`：

   ```json
   {
     "r": { "version": "4.5.3", "installers": { "win-x64": { "url": "...", "sha256": "..." } } },
     "packages": {
       "DESeq2": {
         "source": "bioc", "needsCompilation": true,
         "win-x64": { "version": "1.50.2", "built": "4.5.1", "sha256": "...",
                     "urls": ["https://bioconductor.org/.../DESeq2_1.50.2.zip", "<镜像>/.../DESeq2_1.50.2.zip"] },
         "darwin-arm64": { "version": "1.50.2", "built": "4.5.1", "sha256": "...", "urls": ["..."] }
       },
       "basilisk": { "runtimeSideEffects": ["conda"] }
     }
   }
   ```

   版本以各平台二进制索引为准。某平台的二进制落后于源码时，按平台分别记录版本，每个平台各自满足全部约束；CI 报告跨平台版本差异，由 W-06 的数值对照覆盖。安装器按 `urls` 顺序下载（上游官方地址与镜像），任一地址的内容只要哈希一致即可使用。
3. **平台验证**（CI 的 Windows、macOS 真机 runner）：用第 5 步的安装器按锁物化，对闭包中每个含编译代码的包执行 `loadNamespace`，再运行引用该环境的模块冒烟测试。失败就视为锁失败，不合入。DESCRIPTION 约束覆盖不到的二进制接口问题（如 Matrix 与 irlba）由这一步发现。
4. **缺口按顺序处理**：官方二进制（P3M 快照与 CRAN 官方中版本一致的任一份）→ 不含编译代码的源码包（`R CMD INSTALL`，无需编译器）→ 补洞仓库（Phi CI 在各平台用官方工具链预构建二进制，发布为 CRAN 式目录并签名）→ 模块不可用。当前已知缺口：GO.db、TxDb、GenomeInfoDbData 这几个数据包，visualization 的 8 个 GitHub 包，以及从 CRAN Archive 取源码的 gghalves，都属于第二类；restfulr 需要编译，P3M 没有它的 Windows 二进制，CRAN 官方有当前版本，快照中的版本与之不一致时进补洞仓库。
5. **安装器**（宿主执行，TypeScript，运行在 utility process 中，与 uv、micromamba 安装器共用下载、校验、原子写入代码）只消费锁，不解析：并行下载 → 逐文件校验 sha256 → 解压到不可变的包存储 `store/r/<platform>/<R minor>/<name>/<version>-<sha 前缀>` → 用目录联接（Windows junction 不需要管理员或开发者模式；macOS 用符号链接）在临时目录组装环境库 → 按拓扑序对源码包执行 `R CMD INSTALL` → 在目标 R 中核对：每个包都从环境库加载、版本与锁一致（包括覆盖了 R 自带版本的推荐包），并对根包执行 `loadNamespace` → 原子改名为正式目录，置为只读，写入 `phi-env.json`。多个环境共享同一份包存储。Windows 上已被 R 会话加载的 DLL 无法替换，所以环境更新总是写入新目录再切换指向，旧目录等没有进程占用后再回收。
6. **R 解释器由 Phi 按锁部署，从不使用用户自己装的 R**。锁的每个平台都有 `runtime` 项，记录 CRAN 官方 R 安装包的路径与 sha256。安装器像对待普通制品一样下载并校验，再解压到 `<phi>/runtimes/r/<platform>/<version>-<sha 前缀>`。整个过程不需要管理员权限，不写 `/Library`，不弹安装向导。用户机器上已有的 R（无论哪个版本）都不参与。
   - macOS（已验证）：用系统自带的 `pkgutil --expand` 展开 CRAN 的 `.pkg`，只取 `R-fw.pkg` 的 payload，不执行安装脚本。CRAN 的 R.framework 在三处写死了 `/Library/Frameworks/R.framework`：`bin/R`、`etc/Makeconf`、`etc/Renviron` 等文本文件，R 自身全部 Mach-O 的加载命令，以及每个含编译代码的 CRAN 包的 `.so`。文本文件改写为私有 `R_HOME`；Mach-O 加载命令改写为 `@executable_path/../../…`（从 `bin/exec/R` 解析到 `R_HOME`，新路径比原路径短，原地写入），再用系统自带的 `/usr/bin/codesign` 做 ad-hoc 重签名。不需要 Xcode 或 Command Line Tools。包二进制在解压进包存储时同样改写，改写后与 R 的安装位置无关。调用方通过 `RHOME` 环境变量指定 `R_HOME`，因为 `Rscript` 中编译进了默认路径。
     只改文本、依赖 R 自带的 `DYLD_FALLBACK_LIBRARY_PATH` 是不够的：原型在装有系统 R 4.4.2 的机器上部署私有 R 4.4.3，`R.version` 报告的是 4.4.2。dyld 优先加载写死路径上的系统 `libR.dylib`，同一进程里混用了两个 R 构建。改写加载命令后，私有 R 报告 4.4.3，`lsof` 显示映射的 12 个 R 镜像全部来自私有目录。
     tcltk 与 X11 模块依赖 CRAN 单独分发的 `tcltk.pkg` 和 XQuartz，与标准安装一样按需加载，不随环境部署。
   - Windows（未在真机验证）：CRAN 的 Inno Setup 安装包以 `/VERYSILENT /SUPPRESSMSGBOXES /CURRENTUSER /TASKS= /DIR=<目录>` 静默安装，不关联文件、不写 R 版本注册表项、不建快捷方式。Windows 上的 R 由可执行文件所在位置确定 `R_HOME`，本身可重定位。Inno Setup 仍会在 HKCU 写一条卸载记录；如需完全避免，由 CI 在 Windows runner 上安装一次后打成 zip，作为 Phi 制品发布，用户机器上只解压。
   - Linux：使用 `conda` 后端（现有锁）。
   - 区域设置：从 Finder 启动的应用没有 `LANG`，R 会以 C locale 运行，无法处理非 ASCII 的文件名和列名（原型中 3 个模板因此失败）。macOS 上环境变量固定 `LC_CTYPE=en_US.UTF-8`，只影响字符编码，界面语言仍跟随用户设置。Windows 上的 R 从 4.2 起本身使用 UTF-8。
7. **隔离**：以 `--no-environ --no-site-file --no-init-file` 启动 R，`R_LIBS` 指向环境库，`R_LIBS_USER`、`R_LIBS_SITE` 指向空目录，用户个人库和 `.Rprofile` 不会混入。
8. **对照**：CI 中用 pak（`pak::lockfile_create`）和 rv 为同一规格生成锁，与 `phi-r` 的闭包和版本逐项比对；两者只作为校验参照，不进入运行时。
9. **notebook**：IRkernel 从 CRAN 二进制安装，内核规格指向运行时目录中的 R。

**制品来源与锁的有效期**

环境默认从上游官方源（及其镜像）下载构建，不要求 Phi 托管全部安装包。锁里的 sha256 保证从哪个地址下载都得到同一份文件，镜像只是传输通道。需要处理的只是“上游删掉锁里记录的文件”这一件事，不同来源的情况不同：

| 来源 | 旧文件是否保留 | 用法 |
| --- | --- | --- |
| PyPI、conda-forge | 永久保留，不可修改 | 直接使用，uv 与 conda 后端无需额外处理 |
| CRAN 的 R 安装包（`bin/windows/base/old/`、`bin/macosx/.../base/`） | 永久保留 | 直接使用 |
| P3M 的 CRAN 日期快照（`packagemanager.posit.co/cran/<日期>/`） | 永久保留 | **CRAN 包的默认来源** |
| GitHub 按 commit 下载 | 基本稳定 | 直接使用，哈希兜底 |
| CRAN 官方二进制（cloud.r-project.org） | 只保留当前版本 | 不作为锁的来源 |
| Bioconductor 已冻结的 release（被新 release 取代后不再更新） | 永久保留 | **Bioconductor 包的默认来源** |
| Bioconductor 当前 release | 补丁版本会替换旧版本 | 不使用 |

实测（2026-12-09，visualization 锁中 220 个 CRAN 二进制）：

- **CRAN 官方的锁几天就会失效**：锁按 cloud.r-project.org 生成，与 8 天前的 P3M 快照相比已有 9～11 个包换了版本；与 13 个月前的快照相比有 130 个。在旧快照中抽查 12 个换过版本的包，旧文件在 P3M 快照里全部仍可下载（HTTP 200），在 CRAN 官方已全部删除（HTTP 404）。
- **P3M 快照覆盖率**：Windows 220 个全有；macOS arm64 缺 1 个（ggiraph）。快照中的二进制是 Posit 自行构建的，与 CRAN 原文件哈希都不同，但 R 版本（4.5）与系统最低版本（macOS 11）一致，且不链接 `/Library/Frameworks/R.framework` 中的 `libR.dylib`。是否能与 CRAN 的 R 和 Bioconductor 二进制一起加载，由第 3 步的平台验证断言，不预设。
- **Bioconductor**：P3M 不提供 Bioconductor 的 Windows 与 macOS 二进制（索引为空），只能用 bioconductor.org。按 Bioconductor 的发布规则，release 被下一个 release 取代后即冻结。当前 release 为 3.24，3.22 已冻结：其 Windows、macOS 二进制与源码索引的最后修改时间都是 2026-07-30，此后未再变化。visualization 的闭包中有 6 个 Bioconductor 包，chromatin-profiling 有 51 个，single-cell-seurat 有 14 个。

据此，**锁只引用不可变的来源，生成后长期有效，不需要跟随上游更新**：

1. **CRAN 取日期快照，Bioconductor 取已冻结的 release**：规格写 `cran: p3m@<日期>` 与一个已冻结的 `bioconductor` 版本，R 的 minor 版本随 Bioconductor 版本确定（3.22 对应 R 4.5）。CRAN 每天更新，但快照里的文件不变；Bioconductor 当前 release 的补丁也不会影响已冻结的 release。
2. **依赖一致性由“同一时点”保证**：同一日期的 CRAN 快照是一组经 CRAN 检查、互相兼容的包；已冻结的 Bioconductor release 里的包在发布时一起构建和检查过。解析器在 CI 中逐条校验两者合并后的版本约束，不满足就换快照日期（实测 Bioconductor 3.22 配 2026-12-01 的 CRAN 快照无冲突），不从历史版本里挑包拼凑。再由第 3 步在真机上加载并运行，覆盖约束管不到的二进制接口问题。
3. **升级是主动决定，不是被迫跟随**：环境升级的节奏由我们定，例如随 R minor 版本每年一次，届时换一个新的快照日期和下一个已冻结的 Bioconductor release，重新生成锁、完成平台验证后发布插件的 minor 版本。不升级时，旧锁一直可用。
4. **补洞仓库只放缺口**：只有快照和冻结 release 里都没有二进制、又含编译代码的包，才由 Phi CI 预构建后放进补洞仓库。visualization 目前只有 ggiraph 的 macOS arm64 版一个；restfulr 的 Windows 版也属于这一类。规模按“个”计，不按“全部依赖”计。
5. **兜底检查**：CI 每周对已发布的锁做一次可下载性抽查，用于发现上游意外删除文件（例如 P3M 停止服务）。这只是兜底，不是常规维护手段。

全量镜像（把每份锁引用的全部文件放进 Phi 制品仓库）只作为企业内网或离线部署的可选项，不是默认依赖。

**原型验证**（`prototypes/phi-r/`，visualization 插件的 visualization 环境，R 包与现有 conda 规格一一对应；macOS arm64 上完整物化并运行，Windows 只做到解析、下载与制品校验）。当前锁为 R 4.5.3 + Bioconductor 3.22，R 解释器由安装器按锁部署：

| 项目 | 结果 |
| --- | --- |
| 解析（`r-lock.R`，在 Phi 部署的 R 4.5.3 上运行） | 两个平台闭包各 247 个包：226 个二进制（111 个含编译代码）、9 个源码包（8 个 GitHub 包与 gghalves）、12 个推荐包使用 R 自带版本；无版本冲突。制品缓存命中时重新解析 24.8 秒，两次生成的锁逐字节一致 |
| 跨平台版本差异 | 2 个（openssl、S7 的 Windows 二进制落后一个版本）。R 4.4 时为 30 个，因为 CRAN 的 R 4.4 macOS 二进制已停止更新 |
| 冷安装（制品已在本地下载缓存中，机器上没有 R 4.5） | 60.2 秒：部署 R 运行时 2.6 秒（展开、改写 37 个 Mach-O 并重签名），226 个二进制校验、解压并改写 112 个含编译代码的包 2.3 秒，建联接 15 毫秒，9 个源码包 11.3 秒，校验 43.9 秒 |
| 校验 | 247 个包的库位置与版本全部符合锁，260 个命名空间全部加载成功；运行中的 R 版本与锁一致；`lsof` 确认进程中没有从 `/Library/Frameworks/R.framework` 映射的镜像。首次校验的耗时主要是 macOS 对新动态库的首次加载开销 |
| 包存储已有时重建环境 | 3.4 秒；已是最新时重跑不到 1 毫秒 |
| 功能 | 211 个模板全部按各自示例跑通：并行 10 个，62.3 秒，单模板中位数 2.1 秒。测试进程用 `env -i` 启动，不继承用户的 PATH、LANG 或 R 配置 |

**R 4.4 → 4.5 升级**（同一组 211 个模板，同一台机器）：约 100 个包的版本变化，其中有大版本升级：ggtree 3.14 → 4.0.5、ggpubr 0.6.3 → 1.0.0、ggsci 4 → 5、rstatix 0.7 → 1.1、S7 0.2 → 1.0、fs 1 → 2。结果没有引入错误：
- 211 个模板全部通过，与 R 4.4 相同。
- 逐像素对比：168 个一致；20 个是模板本身的随机性（R 4.5 两次运行之间同样不一致）；23 个有确定性差异，差异像素不超过 4.9%。逐个查看最大的 8 个，都是外观变化：ggplot2 4.0.2 → 4.0.5 调整了多个图例的排列顺序，ggrepel 的标签位置略有不同。数据、布局、配色都没有变化。
- 日志对比：只有 2 个模板的输出不同。tree-phylo_rings 的 ggtree 弃用警告在 4.0 中消失了；heatmap-enrichment_zoom 中，ComplexHeatmap 2.26 新增了一条建议安装 magick 以改善栅格化的提示。两个版本中的弃用警告来源相同，都来自 ggcor、linkET 的旧代码与 `aes_string()`，需要在模板侧处理。
- R 4.4 的原型使用用户自装的 R 4.4.2，而 CRAN 二进制包是用 4.4.3 构建的，211 个模板的日志里共有 478 条 `package was built under R version 4.4.3` 警告。由 Phi 部署与 CRAN 构建版本一致的 R 后，这些警告全部消失。

R 4.4 原型（用户自装的 R 4.4.2、Bioconductor 3.20）与现有 conda 环境的对比：211 个模板两边都全部通过，conda 用时 83.8 秒、中位数 4.5 秒，`phi-r` 用时 58.7 秒、中位数 2.7 秒。逐像素对比中，179 个一致，20 个是模板随机性，12 个由 ggplot2 4.0.2 与 4.0.4 的差别引起，差异像素不超过 3.1%。

原型暴露的上游问题，均已在实现中处理：
- 私有 R 与系统 R 冲突：macOS 上只改写文本、不改写 Mach-O 加载命令时，同 minor 版本的系统 R 会被加载进私有 R 的进程（见第 6 步）。校验步骤用 `lsof` 断言进程中没有系统 R 的镜像。
- 测试进程不继承 `LANG` 时，3 个模板因无法处理非 ASCII 文件名（`龙.svg`）和列名（`Flow(m³/s)`）而失败。与从 Finder 启动应用的情形相同，现在由环境变量固定 `LC_CTYPE`。
- 解析器的制品缓存原来按“仓库 ID + 路径”寻址，不同 Bioconductor release 的同名源码包会互相覆盖。现在改为按完整 URL 寻址。
- CRAN 的 R 4.4 macOS 索引仍列出 gghalves 二进制，文件却已删除。解析器在下载失败时退回同版本的源码，且只接受不含编译代码的源码；已下架的包在规格中用 `archived` 显式钉住版本。
- Windows 二进制索引没有 `NeedsCompilation` 字段，是否含编译代码改为由制品中有无 `libs/` 判断。
- 纯 R 包二进制的 `Built:` 字段平台为空，只有含编译代码的包才校验平台。
- 从 GitHub codeload 下载时，12.6MB 的 tarball 被截断，sha256 校验拒绝了它。上游会被限流（cloud.r-project.org 返回 429），镜像的索引文件与源站也不是逐字节一致，因此必须按制品哈希校验，并能在多个地址之间重试。
- 尚未处理：原型的锁按 cloud.r-project.org 生成，属于可变来源，几天内就会有文件被删除（见“制品来源与锁的有效期”）。正式实现需改为 P3M 日期快照。

**验收标准**
- 固定快照下，CI 重新生成 `r.lock.json` 与仓库内容逐字节一致；与 pak、rv 生成的锁相比，闭包和版本没有差异（列入例外清单并说明原因的除外）。
- 把 single-cell-seurat 与 chromatin-profiling 合并规格的 CRAN 快照改为 2025-11-03 后，解析器失败，输出 enrichplot → ggtangle 的冲突链，并给出能满足约束的快照日期。
- 用户机器上的安装过程不发起任何索引请求；断网时，只要本地有制品缓存，安装就能完成。
- visualization 锁中除 Bioconductor 包和列出的缺口包外，CRAN 二进制全部来自 P3M 日期快照；锁生成 30 天后，按原锁重新安装仍然成功。
- 锁中不出现 cloud.r-project.org 或 Bioconductor 当前 release 的地址（校验器断言）；补洞仓库中的文件数在 CI 中报告。
- 环境内加载的 Matrix 版本与锁一致，而不是 R 自带的版本。
- Windows 上有 R 会话正在使用某个环境时更新该环境，更新成功，正在运行的会话不受影响。
- 全新 Windows 机器（普通用户权限，无 Rtools、无 WSL2，项目路径含空格和中文）上：single-cell-seurat 环境安装后完成 QC → 聚类；chromatin-profiling 环境完成 DiffBind 差异结合分析。
- 篡改缓存中任一二进制包后安装失败并报出包名；用户个人库中存在冲突版本的 ggplot2 时，环境内加载的仍是锁定版本。
- 机器上没有 R 时，安装器自动部署锁中钉住的 R，不需要管理员权限，也没有交互。机器上已装同 minor 版本的系统 R（macOS 的 `/Library/Frameworks`、Windows 的 Program Files）时，环境内的 `R.version` 与锁一致，进程中没有系统 R 的镜像或 DLL。
- 不带 `LANG` 启动时（模拟从 Finder 或开始菜单启动），含中文的文件名和含 `³` 的列名能正常读取。
- 安装与 single-cell-seurat 环境重叠约 80% 的第二个 R 环境时，新增磁盘占用不超过第一个环境的 25%。
- chromatin-profiling、single-cell-seurat、visualization 三个环境的 Windows 安装不触发任何编译。

**工期** 内容侧 7 人日（解析器与冲突报告 2.5、平台验证 CI 1.5、规格推导 1、补洞仓库与可下载性抽查 1.5、pak 与 rv 对照 0.5）；宿主安装器与 R 运行时安装由主仓库排期。

### W-04 Nextflow：Windows 上禁用，下游步骤移出 Nextflow

**问题**
1. Nextflow 依赖 POSIX shell 和 Java，不支持原生 Windows；nf-core 流程中的进程还需要 bioconda 的 Linux 工具或容器。
2. 上游流程本来就不适合在 Windows 笔记本上运行：输入是几十到几百 GB 的 FASTQ，STAR 建索引需要约 32GB 内存，结构预测需要 GPU。
3. 直接禁用会误伤下游能力：部分下游步骤目前只以 Nextflow wrapper 的形式存在。最关键的是 `local/differential-expression`（deseq2、edger、limma、qc、timeseries、visualization），它是 bulk-rna-seq 的必需依赖（B-04），single-cell 的 pseudobulk 出口也指向它。它的每个进程其实只是一份 R 模板脚本（例如 `deseq2_differential.R`），环境只有 DESeq2、limma、BiocParallel、ashr。插件引用的 `nf-core/modules/mageck-test`、`crisprcleanr-normalize`、`seacr/callpeak` 等也属于这一类。

**根因** wrapper 被当成了“调用任何工具”的通用机制，没有区分“需要 Linux 工具链的多进程上游流程”和“只调用 R/Python 库的单进程下游步骤”。

**方案**
1. **划界**：Nextflow 只承载多进程的上游流程（比对、定量、变异检测、组装、结构预测等）。**单进程、只调用 R/Python 库的下游步骤一律做成插件模块**，不经过 Nextflow。
2. **迁移**：
   - `local/differential-expression/*` 的 R 模板改写为 bulk-rna-seq 的 R 模块（`rna_de`，支持 DESeq2/edgeR/limma-voom），依赖走 W-03，Windows 上有二进制。这同时解决 E-02 中 bulk-rna-seq 与 proteomics 手写 limma 风格检验的问题。single-cell 的 pseudobulk 出口改为指向该模块。原 wrapper 保留，供 Nextflow 流程内部组合使用。
   - 新增测试，列出所有“单进程且环境只含 R/Python 库”的 wrapper，作为迁移候选；被插件引用的逐个处置：迁入插件模块，或在 Windows 上标为不可用并给出替代路线。
3. **wrapper 平台声明**：`wrapper.yaml` 新增 `platforms`，`generate-wrappers.py` 为所有 Nextflow wrapper 写入 `[linux-x64, darwin-arm64, darwin-x64]`。引擎在 Windows 上不注册 wrapper 工具，`wrapper_search` 也不返回它们。agent 看不到这些工具，就不会规划不可行的路线，也省掉了这部分工具 Schema 的上下文开销。
4. **依赖带平台条件**：`dependsOn` 支持 `{ id, platforms }`。插件在 Windows 上安装时跳过这类依赖，不下载 Java 和 Nextflow。
5. **知识层给出替代路线**：L1 矩阵中的上游主题在 Windows 上标注“在服务器或 HPC 运行对应 nf-core 流程，再导入结果”，并写明流程输出与本插件导入工具的对应关系，例如 nf-core/rnaseq 的 `salmon.merged.gene_counts.tsv` → `rna_inspect`。导入模块在所有平台都可用。

**验收标准**
- Windows 上不注册任何 wrapper 工具；`wrapper_search` 返回空结果并附替代路线说明；在 Windows 上安装 bulk-rna-seq 不会下载 Java 或 Nextflow。
- Windows 上 bulk-rna-seq 的 计数表 → DESeq2 → 富集 全程不经过 wrapper；同一输入在 Linux wrapper 路径上的结果与之相比，log2FC 相对差 < 1e-6，padj 排序一致。
- 测试断言：没有任何插件把 Nextflow wrapper 作为无平台条件的必需依赖。
- 迁移候选清单中被插件引用的条目全部有处置记录。

**工期** 4 人日（差异表达迁移 2，其余候选处置 1，平台声明、依赖条件与测试 1）。

### W-05 脚本可移植性

**问题** 对 `resources/` 下全部脚本与 fragments 的扫描结果：

| 问题 | 数量 | 涉及 | Windows 上的后果 |
| --- | ---: | --- | --- |
| `read_text()`/`write_text()` 未指定编码 | 72 处 | 22 个包 | 中文 Windows 默认编码为 GBK（cp936），读写 UTF-8 文件出现乱码或 `UnicodeDecodeError` |
| 文本模式 `open()` 未指定编码 | 13 处 | 4 个包 | 同上 |
| 外部命令（`subprocess`） | 15 处 | 7 个包 | 依赖 `PATH` 与可执行文件扩展名；未在模块中声明 |
| 按 `/` 拆分或拼接路径 | 8 处 | protein-design、visualization | 本机 Windows 路径为 `C:\...`，拆分结果错误 |
| 软链接 | 3 处 | visualization | Windows 需开发者模式或管理员权限 |
| `shell=True` / R `system()` | 2 处 | literature-library、visualization | 依赖 POSIX shell |
| `multiprocessing` | 2 处 | skill-creator | Windows 为 spawn 语义，缺少 `__main__` 保护会递归启动 |

另有一个隐性问题：脚本工具把一份 JSON 写到 stdout，且普遍使用 `ensure_ascii=False`。Windows 上 stdout 默认按控制台代码页编码，输出含中文时会抛 `UnicodeEncodeError`，整个工具调用失败。

**方案**
1. `phikit.io`：`read_text`、`write_text`、`open_text` 默认 UTF-8；表格写出统一 `newline=""`，避免 CRLF 混入 TSV；`replace_with_retry` 处理 Windows 上目标文件被占用时 `os.replace` 失败的情况。
2. `phikit.emit`：stdout 以 UTF-8 字节写出（`sys.stdout.buffer`），不依赖控制台编码。
3. 引擎在运行脚本工具时设置 `PYTHONUTF8=1`、`PYTHONIOENCODING=utf-8`（需主仓库配合，作为兜底）。R 4.2 及以上在 Windows 上默认使用 UTF-8，R 侧只需在读写函数中显式写 `encoding = "UTF-8"`。
4. 路径一律用 `pathlib`（R 用 `file.path`/`normalizePath`）；软链接改为“尝试链接，失败则复制”；`shell=True` 与 `system()` 改为参数列表调用；外部命令写入 `module.yaml` 的 `requires.cli`，执行前在环境内解析。
5. 新增可移植性检查 `tests/portability.test.mjs`，对上表各项做 AST/正则扫描，新代码出现即失败。

**验收标准**
- 可移植性检查对全部脚本通过（上表计数全部为 0，或列入带理由的例外清单）。
- 在 `PYTHONUTF8` 未设置、系统区域为简体中文的 Windows 上，对含中文样本名的输入运行各插件冒烟测试，stdout JSON 能被正确解析。
- 项目路径含空格和中文、总长度超过 200 字符时，冒烟测试通过。

**工期** 3 人日。

### W-06 平台测试矩阵

**问题** 目前没有任何按平台的构建或测试；锁文件也只证明“能求解”，不证明“能运行”。

**方案** CI 增加四类作业：

| 作业 | 平台 | 内容 | 触发 |
| --- | --- | --- | --- |
| 锁生成与可用性 | 全部 4 个平台 | 按后端生成锁（`uv.lock`、`r.lock.json`、conda 锁），写出不可用记录，生成 `platform-matrix.json`；与 pak、rv 对照；R 锁在 Windows、macOS 真机上做加载验证（W-03） | 环境规格变化时 |
| 原生测试 | linux-x64、darwin-arm64、win-x64 | 从锁构建环境，运行插件测试；同一组测试数据的输出跨平台比对 | 每个 PR（按变更插件筛选） |
| Windows 全新用户冒烟 | win-x64（普通用户权限，无 WSL2、Rtools、Python、R，用户名含中文） | W-01 验收中的三条端到端流程；哈希篡改与用户库隔离测试 | 每日 |
| 可移植性检查 | 任意 | W-05 的静态检查 | 每个 PR |

**验收标准** 四类作业都已接入；有 `win-x64` 锁的环境，其插件测试在 Windows 作业中全部通过；`platform-matrix.json` 与仓库中的锁和不可用记录一致。

**工期** 2.5 人日。

---

## 8. 目标架构：skill 承载知识、脚本承载模块、层级化渐进加载

### 8.1 原则

| 层 | 承载什么 | 不承载什么 |
| --- | --- | --- |
| **Skill（知识）** | 标准分析流程；每个环节回答什么问题；何时做、何时跳过；方法与工具如何选；参数起点；质控与验收标准；结果怎么读；下一步去哪 | 实现细节；完整参数清单（交给工具 Schema）；代码 |
| **脚本（模块）** | 一个模块完成一个分析功能，输入输出明确，参数是真实的判断点，输出带机器可读的验收结果 | 流程决策；跨模块的选择逻辑 |

两层之间靠两件事对齐：**主题 ID**（知识文档、模块、工具分组共用同一个 ID）和**验收标准**（文档里写的阈值，模块输出里有对应的 `gates` 判定）。

参考图示：左列是分析主题（质控、降维、整合、聚类、差异表达、细胞类型预测、轨迹推断），每一行对应 Seurat、Bioconductor、Scanpy 三个技术栈，单元格分别是“文档”和“可执行内容”；轨迹推断在 Bioconductor 一栏为空，即**能力缺口显式可见**。本方案把这张矩阵作为每个组学 skill 的入口。

### 8.2 现状差距

| skill | frontmatter（工具声明）字节 | 正文（知识）字节 | references |
| --- | ---: | ---: | --- |
| single-cell/seurat-workflow | 36,601 | 6,634 | playbook + step-notes |
| single-cell/scanpy-workflow | 35,674 | 7,460 | playbook + step-notes |
| single-cell-atac/scatac-workflow | 36,626 | 8,917 | playbook + step-notes + 红线表 |
| spatial-transcriptomics/spatial-workflow | 35,430 | 8,501 | playbook + step-notes + 红线表 |
| bulk-rna-seq/rnaseq-workflow | 30,205 | 3,278 | 仅 playbook |
| mendelian-randomization/mr-workflow | 8,561 | 711 | 仅 playbook |
| statistical-genetics/gwas-workflow | 9,667 | 1,052 | 仅 playbook |

结论：
1. **结构倒置**：工具声明是正文的 4–12 倍；“何时用哪个工具”的规则大量写在 220–1000 字符的工具描述里，随 Schema 一起常驻上下文。
2. **知识层不均**：single-cell、scATAC、spatial、metabolomics、metagenomics 已有 `step-notes/` 与 `analysis-playbook.md`，可直接重组；其余 15 个插件只有一份 playbook，需要补写。
3. **没有统一的主题索引**：single-cell 的 `steps.json` 是渲染配置，不是知识索引；其他插件没有对应物。
4. **验收标准只在文档里**：工具输出中没有统一的质控判定字段，agent 只能每次重读文档来判断是否合格。

### 8.3 四层渐进加载

| 层 | 内容 | 位置 | 何时进入上下文 | 体积预算 |
| --- | --- | --- | --- | --- |
| L0 入口 | 插件负责什么、不负责什么、接受什么输入 | agent `description`；SKILL.md `description` | 常驻（主 agent 与子 agent） | ≤ 400 字符 |
| L1 流程地图 | 主题 × 技术栈矩阵；标准流程顺序；技术栈选择规则；全局红线 | SKILL.md 正文 | 子 agent 激活该 skill 时 | ≤ 8KB |
| L2 主题决策 | 某个主题的：何时做/跳过、方法选择决策表、参数起点、验收标准、结果解读、常见失败、下一步 | `references/topics/<NN-topic>/README.md` | agent 进入该主题前读取 | 每篇 ≤ 6KB |
| L3 技术栈细节 | 该主题在某个技术栈下的实现要点：API 语义、版本差异、对象结构、已知坑 | `references/topics/<NN-topic>/<stack>.md` | 只在该技术栈、该主题下读取 | 每篇 ≤ 4KB |
| 模块 | 可执行代码与工具声明 | `scripts/modules/<topic>/`、`tools/<topic>.yaml` | 工具 Schema 按分组注册（§8.6）；代码只执行不读入 | 每组工具 Schema ≤ 8KB |

一次典型会话的加载路径：L0（委派）→ L1（选技术栈、定流程）→ 对当前主题读 L2 → 必要时读 L3 → 调用模块 → 读模块输出的 `gates` → 进入下一个主题。**每一步只读当前需要的那一篇**，而不是一次性带上整个插件的知识与全部工具。

### 8.4 目录布局

以 single-cell 为例（两个 skill 合并为一个，技术栈作为第二维度）：

```text
resources/plugins/single-cell/
  phi-package.yaml
  agents/SingleCell.md                    # L0：边界与委派
  environments/single-cell-{seurat,scanpy}/         # 由 derive-envs 从各模块 module.yaml 生成（§7 E-03）
    <stack>/locks/<platform>.txt          # 或 <platform>.unavailable.json（§7 W-01）
  skills/single-cell-analysis/
    SKILL.md                              # L1：主题 × 技术栈矩阵 + 流程 + 选择规则
    topics.yaml                           # 机器可读索引（主题、依赖、技术栈支持、工具分组、验收项 ID）
    tools/                                # 工具声明，按主题分组（§8.6）
      00-inspect.yaml
      01-qc.yaml
      ...
    references/
      topics/
        01-quality-control/
          README.md                       # L2
          seurat.md                       # L3
          bioconductor.md                 # L3（不支持时写明替代路径）
          scanpy.md                       # L3
        02-dimensionality-reduction/ ...
        03-integration/ ...
        04-clustering/ ...
        05-differential-expression/ ...
        06-celltype-annotation/ ...
        07-trajectory/ ...
        extended/                         # 组成差异、细胞通讯、调控子、基因集打分
      maintainers/                        # 溯源、移植记录，不面向 agent
    scripts/
      _phikit/                            # 内嵌共享库（F-01）
      modules/
        qc/                               # 一个模块一个功能
          module.seurat.yaml              # 方法、实现、依赖（§7 E-01），每个技术栈一份
          module.scanpy.yaml
          seurat.R
          scanpy.py
        reduce/ ...
        ...
      run_chain.{R,py}
      build_notebook.py
    assets/
      fragments/{seurat,scanpy}/          # 教学代码片段，模块与 notebook 共用
      steps.json                          # notebook 渲染配置（保留）
    schemas/
```

合并两个 skill 的理由：主题、验收标准、结果解读在两个技术栈之间是同一份知识，现在被复制在两份 `analysis-playbook.md` 和两套 `step-notes/` 里；技术栈差异只属于 L3。是否合并由评审决定；若不合并，L2 文档放到插件级 `references/`（需 Plugin 契约允许，见 §8.8），两个 skill 共同引用。

### 8.5 规范

#### 8.5.1 SKILL.md 正文（L1）模板

```markdown
# 单细胞转录组分析

## 选择技术栈
- 用户明确偏好优先；只给文件时 `.rds` → Seurat，`.h5ad` → Scanpy，只有 10x 矩阵时询问。
- 一次分析不混用技术栈；跨栈交接只通过 pseudobulk 计数表或显式格式转换。

## 流程地图

| # | 主题 | 回答的问题 | 何时跳过 | Seurat | Bioconductor | Scanpy | 验收项 |
|---|---|---|---|---|---|---|---|
| 0 | 数据检查 | 对象里有什么、能做哪几步 | 从不跳过 | `sc_inspect` | — | `sc_py_inspect` | — |
| 1 | 质量控制 | 哪些细胞和基因可信 | 对象已过滤且有记录 | `sc_qc` | 未支持 → 用 Seurat 路 | `sc_py_qc` | QC-1…QC-4 |
| 2 | 降维 | 用多少主成分刻画变异 | — | `sc_reduce` | 未支持 | `sc_py_reduce` | DR-1、DR-2 |
| 3 | 数据整合 | 批次是否掩盖生物学差异 | 单批次，或批次与条件完全混杂 | `sc_integrate` | 未支持 | `sc_py_integrate` | INT-1…INT-3 |
| 4 | 聚类 | 细胞分成几群、是否稳定 | — | `sc_cluster` | 未支持 | `sc_py_cluster` | CL-1、CL-2 |
| 5 | 差异表达 | 群间/条件间差异基因 | — | `sc_markers` + `sc_pseudobulk` → DE wrapper | 未支持 | 同左（`sc_py_*`） | DE-1…DE-3 |
| 6 | 细胞类型注释 | 每群是什么细胞 | 已有可信注释 | `sc_annotate` | 未支持 | `sc_py_annotate` | AN-1、AN-2 |
| 7 | 轨迹推断 | 细胞是否处在连续过程中 | 问题是离散分组而非过程 | `sc_trajectory` | 未支持 | `sc_py_trajectory` | TR-1、TR-2 |

每个主题开始前读 `references/topics/<NN-主题>/README.md`；需要技术栈细节时再读同目录下 `<stack>.md`。

## 全局红线
- 细胞级检验结果不能当作条件间结论；条件比较必须走样本级（pseudobulk）。
- ……（≤ 10 条）
```

要求：
- 矩阵中每个非空单元格必须对应一个存在的工具；“未支持”必须写替代路径。由测试与 `topics.yaml` 交叉校验。
- 正文不重复工具参数，只写判断。

#### 8.5.2 主题文档（L2）模板

```markdown
# 1 质量控制

## 目的
## 何时做 / 何时跳过
## 方法选择
| 数据条件 | 推荐 | 备选 | 不要用 |
## 参数起点与调整规则
| 参数 | 起点 | 依据 | 何时调整 |
## 验收标准
| ID | 指标 | 通过 | 警告 | 失败 | 失败时怎么办 |
| QC-1 | 过滤后细胞保留率 | ≥ 70% | 50–70% | < 50% | 检查阈值是否按样本分布设定，放宽 mt_max 后重读分布 |
| QC-2 | 线粒体比例阈值来源 | 基于分布（MAD/分位数） | 固定经验值 | — | 改为按样本 MAD |
## 结果怎么读
## 常见失败与根因
## 下一步
```

要求：
- 验收标准必须**可量化**，或可以明确判定；每一项有稳定 ID。
- 每个 ID 必须在对应模块输出的 `gates` 中出现（§8.5.4），测试交叉校验。
- 现有 `step-notes/<step>.md` 和 `analysis-playbook.md` 按主题拆分迁入，不重写已验证的内容。

#### 8.5.3 技术栈文档（L3）

只写该技术栈特有的内容：对象结构与数据位置（如 Seurat assay/layer、AnnData layers/obsm）、版本语义变化（如 scanpy 1.13 accessor、anndata 0.13 弃用 `.raw`）、与其他栈的已知数值差异、已踩过的坑。不重复 L2。

#### 8.5.4 模块与标准输出信封

**一个模块 = 一个分析功能 = 一个工具**，按技术栈各一份实现。模块内部仍通过 `assets/fragments/` 执行分析代码，保证 notebook 与工具同源（沿用 single-cell 0.6.0 的做法）。每份实现都有对应的 `module.<stack>.yaml`（§7 E-01），它同时决定：L2 文档能宣称什么方法、环境里要有什么包、在哪些平台可用。

模块必须同时提供两种入口：
- 命令行入口：供脚本工具调用；
- 函数入口 `run(ctx, params) -> Envelope`：供 `run_chain` 在同一进程内调用（C-02）。

所有模块输出统一信封（由 `phikit` 生成，作为 `schemas/envelope.json` 的公共部分）：

```json
{
  "module": "qc",
  "topic": "01-quality-control",
  "stack": "scanpy",
  "method": { "name": "per-sample MAD thresholds; Scrublet doublets", "implementation": "reference", "package": "scanpy", "version": "1.13.0" },
  "host": { "platform": "win-x64", "executor": "native" },
  "status": "ok",
  "gates": [
    { "id": "QC-1", "status": "pass", "value": 0.83, "threshold": ">=0.70" },
    { "id": "QC-2", "status": "warn", "value": "fixed", "message": "mt_max 为固定值，建议按样本 MAD" }
  ],
  "metrics": { "n_cells_before": 12000, "n_cells_after": 9960 },
  "outputs": { "object": "results/qc.h5ad" },
  "artifacts": ["figures/qc_violin.png"],
  "next": ["02-dimensionality-reduction"],
  "x-scientificContext": { }
}
```

- `status` 为 `ok` / `warn` / `fail`，取 `gates` 中最差的一项。
- `gates` 是 agent 判断“能否进入下一主题”的唯一依据，不需要为此重读文档。
- `next` 来自 `topics.yaml` 的依赖关系，不由模块自行决定。
- `method` 由 `phikit` 根据 `module.yaml` 与运行时实际包版本填写；`host` 由引擎提供的环境变量填写。两者让报告和溯源能说清“用什么方法、哪个实现、在哪运行”。

工具声明的约束：
- `description` ≤ 300 字符，只写做什么、输入、输出；
- 参数只暴露真实的判断点，其余参数取 L2 文档中的起点值，可通过 `config` 文件覆盖。

#### 8.5.5 `topics.yaml`

```yaml
schemaVersion: 1
stacks: [seurat, bioconductor, scanpy]
topics:
  - id: 01-quality-control
    title: 质量控制
    requires: [00-inspect]
    toolGroup: qc
    gates: [QC-1, QC-2, QC-3, QC-4]
    support:
      seurat:
        tool: sc_qc
        module: qc/module.seurat.yaml
        platforms:                   # 由 platform-matrix.json 生成，勿手写
          linux-x64: native
          darwin-arm64: native
          darwin-x64: native
          win-x64: native            # phi-r 后端，Bioconductor 官方 Windows 二进制（W-03）
      bioconductor: { status: unsupported, alternative: seurat }
      scanpy:
        tool: sc_py_qc
        module: qc/module.scanpy.yaml
        platforms: { linux-x64: native, darwin-arm64: native, darwin-x64: native, win-x64: native }
```

它是唯一的机器可读索引：L1 矩阵、工具分组、链式执行顺序、验收项交叉校验、notebook 预设都从它派生或与它比对。手写的只有主题、依赖、验收项和工具名；`platforms` 由 §7 W-01 的可用性矩阵生成。于是参考图中的“主题 × 技术栈”矩阵多了第三维“平台”，但 L1 正文只在非原生的单元格加一个标注，不展开成三维表。

### 8.6 工具按主题分组、按需加载

**问题**
Skill 契约 §5.2 规定脚本工具在会话开始时为 `attachTo` 中的 agent 全部注册。即使知识文档做到了渐进加载，工具 Schema 仍然一次性常驻。

**方案（需 Phi 主仓库配合，Skill 契约 1.3.0，仅新增字段）**

```yaml
phi:
  environment: plugin:single-cell-scanpy
  toolGroups:
    - id: core
      load: eager                    # 会话开始即注册：inspect、qc、run_chain
      scripts: ./tools/core.yaml
    - id: trajectory
      load: on-demand
      scripts: ./tools/07-trajectory.yaml
      stack: scanpy                  # 只在选择 scanpy 技术栈时可加载
```

- 引擎新增核心工具 `skill_load_tools({ skill, group })`：注册该组工具，返回已注册的工具名；同一会话内幂等。
- 现有的 `phi.scripts` 保持有效，视为一个 `load: eager` 的默认组；旧插件无需改动。
- `tools/*.yaml` 中的条目格式与现有 `phi.scripts` 条目完全相同，只是从 frontmatter 移出，SKILL.md 因此回到“知识文档”的本来面目，并且仍是合法的 Agent Skill。

**过渡方案（不改引擎）**
1. 先完成工具描述瘦身（C-05），把“何时用”移到 L2。
2. 工具声明仍放在 frontmatter，但按主题排序并加注释分隔，为迁移做准备。
3. 若评审认为技术栈拆分的收益足够，可临时把 single-cell 拆成两个 agent（每个 agent 只挂一个技术栈的工具），代价是主 agent 多一段委派描述。

**验收标准**
- single-cell 选定一个技术栈后的会话：会话开始时注册的工具 ≤ 6 个，工具 Schema ≤ 12KB（现状为 32 个、约 55KB）。
- 完成一条 QC → 降维 → 聚类 → 注释 的流程，会话中累计注册的工具 Schema 不超过现状的 40%。
- 未迁移的插件行为不变（回归测试全部通过）。

### 8.7 迁移步骤

1. **试点 single-cell**（依赖 F-01、D-01）
   - 由现有 `steps.json` 与两套 `step-notes/` 生成 `topics.yaml` 初稿与主题目录骨架；
   - 两份 `analysis-playbook.md` 按主题拆入 L2，技术栈专属内容拆入 L3；
   - 把 `sc_preprocess` 拆成 `reduce` 与 `cluster` 两个模块（片段已分开，只需拆适配器），与参考矩阵的主题粒度对齐；旧工具保留一个小版本，标记 `deprecated` 并指向新工具；
   - 模块输出接入标准信封与 `gates`。
2. **推广到已有 step-notes 的插件**：single-cell-atac、spatial-transcriptomics、metabolomics、metagenomics、chromatin-profiling。
3. **补写知识层**：其余插件按同一模板补写 L1/L2，L3 按实际技术栈数量决定。例如 bulk-rna-seq 的矩阵：

   | # | 主题 | DESeq2 | edgeR | limma-voom |
   | --- | --- | --- | --- | --- |
   | 0 | 数据导入与检查 | `rna_inspect`、`rna_tximport` | 同左 | 同左 |
   | 1 | 质量控制与样本关系 | `rna_qc` | 同左 | 同左 |
   | 2 | 批次与协变量 | `rna_batch_correct`（只用于可视化，不进模型） | 同左 | 同左 |
   | 3 | 差异表达 | `rna_de`（R 模块，由 wrapper 迁入，W-04） | 同左 | 同左 |
   | 4 | 多对比整合 | `rna_compare` | 同左 | 同左 |
   | 5 | 富集分析 | `rna_ora`、`rna_gsea` | 同左 | 同左 |
   | 6 | 通路与微环境打分 | `rna_pathway_score`、`rna_tme_deconv` | 同左 | 同左 |

4. **引擎配合项落地后**：启用 `toolGroups`，把 frontmatter 中的工具声明移入 `tools/`。

### 8.8 契约变更清单（全文汇总，全部为小版本新增）

| 契约 | 版本 | 新增内容 | 是否需要主仓库改动 |
| --- | --- | --- | --- |
| Environment | 1.3.0 → 1.4.0 | 平台 `win-x64`；`backend: conda \| uv \| phi-r`；`uv` 后端的 `pyproject.toml` + `uv.lock` + `python.json`；`phi-r` 后端的 `r.yaml` + `r.lock.json`；`extends: <基础环境>`（合并后整体求解为一份锁）；`<platform>.unavailable.json`；生成文件头约定（§7 E-03、W-01～W-03） | 是 |
| Plugin | 1.1.0 → 1.2.0 | 每个平台“锁或不可用记录”二选一，替代“每个平台必须有锁”；插件环境禁用 bioconda channel（§7 W-01） | 是（校验器） |
| Wrapper | — | `wrapper.yaml` 新增 `platforms`，Nextflow wrapper 默认不含 `win-x64`（§7 W-04） | 是 |
| Package | 1.4.0 → 1.5.0 | `dependsOn` 条目支持 `{ id, platforms }`（§7 W-04） | 是 |
| 运行时 | — | 随应用分发 uv；`phi-r` 安装器与 Windows 上 R 的用户级静默安装；后端分派；包索引镜像配置；Windows 上不注册 wrapper 工具；`PYTHONUTF8` 兜底（§7 W-01～W-05） | 是 |
| Skill | 1.2.0 → 1.3.0 | 模块清单 `module.<stack>.yaml` 约定与校验（§7 E-01） | 校验器放行即可 |
| Skill | 1.2.0 → 1.3.0 | `phi.toolGroups`；核心工具 `skill_load_tools`；`references/topics/` 目录约定（仅约定，不强制） | 是 |
| Skill | 同上 | 工具描述 ≤ 300 字符改为警告级检查 | 否（本仓库测试先行） |
| Agent | 1.0.0 → 1.1.0 | `environments` 与 `environmentFrom: route`（C-03） | 是 |
| Plugin | 1.1.0 → 1.2.0 | 可选插件级 `references/`，供同插件多个 skill 共享知识文档 | 是（校验器放行） |
| Package | 1.4.0 → 1.5.0 | `requires.coreLibs`（F-01 第 2 步）；注册表侧载 `catalog-graph.json`、`previews/` | 是 |
| Artifact | 保持 1.1.0 | 无变化，B-01 是实现修正 | 否 |

### 8.9 第三部分验收标准

- **结构**：试点插件的 SKILL.md 正文 ≤ 8KB，frontmatter 中不再含工具声明（引擎配合前为：工具描述全部 ≤ 300 字符）。
- **一致性**（新增 `tests/topics.test.mjs`）：
  - `topics.yaml` 中每个主题都有 L2 文档，每个“支持”的技术栈都有 L3 文档；
  - L1 矩阵中的每个工具名都已声明，每个已声明工具都出现在矩阵中；
  - L2 中的每个验收项 ID 都至少被一个模块的输出 `gates` 覆盖（用测试数据实际运行断言）；
  - “未支持”单元格都写了替代路径。
- **效率**：§8.6 的工具 Schema 指标；一条 4 主题流程累计读入的知识文档不超过 L1 + 4 篇 L2 + 2 篇 L3（约 40KB），低于现状会话开始时一次性注册的工具 Schema（约 55KB）。
- **行为不回退**：single-cell 迁移前后，同一输入在两个技术栈上的输出逐字段一致（沿用 0.6.0 的 parity 方法）；notebook 预设 self-check 全部通过。
- **可用性评测**：在 `tests/benchmarks/` 中加入 10 个单细胞任务（含“应跳过整合”“批次与条件混杂”“注释面板无可用基因”等陷阱），比较迁移前后：任务成功率不下降，平均 LLM 轮数下降不少于 20%。

---

## 9. 实施顺序

| 阶段 | 内容 | 工期 | 可独立合并 |
| --- | --- | --- | --- |
| 0 止血 | B-01、D-01 | 1 人日 | 是 |
| 1 基础 | F-01、B-03、B-06、D-02、W-05 | 8 人日 | 是 |
| 2 对齐 | E-01（模块清单与三项校验）、E-03 内容侧（推导环境、基础层） | 6 人日 | 是 |
| 3 完整性 | B-02、B-04、C-03、E-02（按插件逐个切换参考实现） | 10.5–12.5 人日 | 按插件逐个合并 |
| 4 平台 | W-01 内容侧（后端字段、不可用记录、模块级剔除、可用性矩阵）、W-02 内容侧（uv 规格与锁、补洞仓库）、W-03 内容侧（R 解析器、平台验证、锁、pak 与 rv 对照）、W-04（差异表达迁移、wrapper 平台声明）、W-06 | 18.5 人日 | 是 |
| 5 效率 | C-04、C-05 | 3.5 人日 | 是 |
| 6 架构试点 | §8 single-cell 试点、C-02 single-cell 部分 | 6 人日 | 是 |
| 7 推广 | §8 推广到其余插件、C-02 其余插件、B-05 | 15–20 人日 | 按插件逐个合并 |
| 引擎配合 | 平台表加 `win-x64`、后端分派、随应用分发 uv、`phi-r` 安装器与 R 运行时安装、镜像配置、wrapper 平台过滤、`extends`、conda 环境内容寻址、`toolGroups`、`phikit@1`、Agent 多环境、插件级 references | 由主仓库排期 | — |

排序理由：

- 阶段 0 修复“产物不展示”这一用户可见的缺陷，只涉及 11 个文件，应立即进行。
- W-05（编码与路径）提前到阶段 1：它不依赖引擎，修完后 macOS/Linux 行为不变，而且 `phikit.io` 是之后所有模块改造都要用的基础。
- E-01 必须先于 E-02、E-03 和 W-01：没有模块清单，就无法推导环境，也无法按模块判断平台可用性。
- W-04 的差异表达迁移可以提前做：它只依赖 R 环境（现有 conda 后端即可运行），迁完后 macOS/Linux 用户也少了一次 Nextflow 冷启动。
- 引擎侧的 Windows 支持可以与阶段 2–4 并行。内容侧先产出 `uv.lock`、`r.lock.json` 和不可用记录，引擎一旦支持就能直接使用。

## 10. 总体指标

| 指标 | 现状 | 目标 |
| --- | --- | --- |
| 不合规的产物描述文件 | 10 个插件 | 0 |
| `write_artifact` 实现数 | 17 | 1 |
| BH FDR 实现数 | 7 | 1 |
| 有模块清单且通过三项对齐校验的分析模块 | 0 | 全部 |
| 文档宣称但环境中没有、且未归类的方法/工具 | 33 处（§7.1 表，待逐条甄别） | 0 |
| 无对照验证的自研统计实现 | 约 20 处 | 0 |
| 手写的环境规格 | 23 | 0（全部由模块推导） |
| 15 个轻量插件实际构建的环境数 | 15 | ≤ 2 |
| 支持的平台 | 3 | 4（含 `win-x64`） |
| 插件环境中的 bioconda 依赖 | 5 个环境 | 0 |
| Windows 上原生可用的环境 | 0 | 23 个全部有锁；个别模块有不可用记录及替代路线 |
| Windows 上不可用的下游模块 | 未标注 | 100% 标注并有替代路线；不依赖 WSL2 |
| 只能经 Nextflow 运行的下游能力 | 差异表达等 | 0 |
| 未指定编码的文本读写 | 85 处 | 0 |
| visualization 主包体积 | ~80MB | ≤ 8MB |
| 主 agent 委派描述 | ~24KB/轮 | ≤ 12KB/轮 |
| single-cell 会话初始工具 Schema | ~55KB（32 个工具） | ≤ 12KB（≤ 6 个工具） |
| 有链式执行的多步插件 | 1 | 5 |
| 声明了必需 wrapper 依赖的插件 | 0 | 全部需要者 |
| 有主题矩阵与验收项交叉校验的插件 | 0 | 全部组学插件 |

## 11. 风险与回退

| 风险 | 缓解 |
| --- | --- |
| `phikit` 内嵌后某插件行为变化 | 迁移按插件逐个合并；每个插件以输出 parity 测试作为合并条件；保留旧函数别名一个小版本 |
| 改 `x-scientificContext` 后旧描述文件读不到 | 门禁库兼容旧键一个小版本 |
| 切换到参考实现后结果数值变化 | 视为方法修正而非回归：CHANGELOG 记录固定数据上的差异；插件升 minor 版本；溯源中的 `method.package/version` 让旧结果可追溯 |
| 参考实现引入更重的依赖，环境变大、构建变慢 | 依赖只进入使用它的技术栈环境；基础层保持精简；构建体积由锁文件 `download-bytes` 在 CI 中设上限并报告变化 |
| 模块级剔除导致同一技术栈在不同平台包集合不同 | 被剔除的包只服务于被剔除的模块；W-06 在各平台运行同一组测试数据并比对输出 |
| 国内直连 PyPI、CRAN、Bioconductor 慢或失败 | 镜像作为必需配置；锁中逐文件哈希，镜像只是传输通道，内容被篡改即安装失败 |
| R 二进制在某平台落后于源码，或新 release 初期 macOS 二进制不全 | 按平台记录实际版本并由 W-06 数值对照覆盖；默认钉住上一个稳定 release，不追新 |
| R 运行时依赖 CRAN 安装包的内部布局（macOS 的 `R-fw.pkg` payload 与写死路径，Windows 的 Inno Setup 参数） | 每次升级 R 版本时，CI 在真机上部署并运行 W-03 的校验（版本一致、没有系统 R 镜像、全部命名空间加载）；Mach-O 中出现不认识的 R.framework 路径时安装器报错，不静默跳过 |
| 自研 `phi-r` 的维护成本 | 用户机器上只做“读锁、下载、校验、解压、联接、核对”，不做解析；解析器用 R 实现、在 CI 中运行，并持续与 pak、rv 对照；rv 满足 W-03 列出的条件后评估替换 |
| 上游制品被替换或删除（Bioconductor 补丁版本、CRAN 只保留当前二进制） | CRAN 取 P3M 日期快照，Bioconductor 取已冻结的 release，两者的文件都不再变化；只有缺口文件进入补洞仓库；CI 每周抽查作为兜底 |
| DESCRIPTION 约束覆盖不到的二进制接口不兼容 | 锁合入前在 Windows、macOS 真机上加载全部含编译代码的包并运行模块冒烟测试 |
| PyPI 依赖悄悄引入重型包（如 harmonypy 0.2.0 引入 torch） | 锁生成时按平台统计下载体积，超出预算即在 CI 报告 |
| 某些编译包没有 Windows wheel 或二进制（如 snapatac2） | 先找同主题的替代实现（scATAC 用 Signac）；构建成本可控的由补洞仓库预构建；都不行则模块在 Windows 上不可用 |
| 合并 single-cell 两个 skill 影响已安装用户 | 插件升 minor 版本；旧工具名保留一个小版本并标 `deprecated` |
| 引擎配合项延期 | 第二、三部分的内容侧步骤都不依赖引擎；锁、不可用记录、模块清单、知识层重组和标准信封先行 |
