# 新增 Workflow Wrappers 第一性原理审计与修复方案

- **状态**: 已完成执行并验收通过（`nf-core/quantms` 已按方案 A 升级至活跃上游 `bigbio/quantms@1.10.0`）
- **日期**: 2026-12-22
- **范围**: `resources/wrappers/workflows/` 下新增的 6 个 workflow（`nf-core/quantms`、`nf-core/sarek`、`local/cutandrun`、`local/rnasplice`、`local/protein_binder_design`、`local/wsi_pathology_cohort`）及其直接关联的 local/nf-core 模块与测试护栏
- **参考契约**: `docs/contracts/wrapper.md` (`contractVersion: 1.0.0`)、`scripts/vendor-pipelines.py`

---

## 1. 第一性原理审计基准与全局现状

一个可在生产环境可靠执行的生信 Nextflow workflow 必须同时满足以下四个不变量：

1. **运行时闭环（Runtime Determinism）**：`manifest.nextflowVersion`、Nextflow 语法特性（如 `topic: versions`、`eval()`）与所声明插件（`nf-schema` / `nf-validation`）在同一 Nextflow 版本下互不冲突。
2. **容器可解析且不可变（Immutable & Resolvable Containers）**：每个 process 必须有真实可拉取且版本锁定的容器镜像（或受控覆写机制 + 完整 Conda 环境），且默认 registry（`quay.io`）显式声明；GPU 运行参数不得污染纯 CPU 任务。
3. **DAG 数据流与文件命名无冲突（Sound Dataflow & No Staging Collisions）**：上下游 channel 真实贯通、queue channel 不被重复消费、传入 CLI 的文件参数个数与工具签名一致、同一 process 的多路输入文件名不冲突。
4. **契约与默认参数无污染（Contract & Parameter Hygiene）**：遵循 `docs/contracts/wrapper.md` §2（默认值仅存在于 `wrapper/params.json`），且 `wrapper/params.json` 不得携带测试配置路径或未插值字面量。

### 1.1 全仓库 14 个 Workflow 对比矩阵

| Workflow | 批次 | 版本 | `nextflowVersion` | 插件依赖 | `dsl=2` 过时声明 | `docker.registry` | 风险评级 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `nf-core/rna-seq` | 基线 | 3.26.0 | `!>=25.04.3` | `nf-schema@2.5.1` | 否 | `quay.io` | 参考基线 |
| `nf-core/scrnaseq` | 基线 | 4.2.0 | `!>=25.10.4` | `nf-schema@2.5.1` | 否 | `quay.io` | 参考基线 |
| `nf-core/ampliseq` | 基线 | 2.18.0 | `!>=25.10.4` | `nf-schema@2.5.1` | 否 | `quay.io` | 参考基线 |
| `nf-core/mag` | 基线 | 5.5.0 | `!>=26.04.0` | `nf-schema@2.5.1` | 否 | `quay.io` | 参考基线 |
| `nf-core/methylseq` | 基线 | 4.2.0 | `!>=25.04.0` | `nf-schema@2.5.1` | 否 | `quay.io` | 参考基线 |
| `nf-core/rnafusion` | 基线 | 4.1.3 | `!>=25.10.4` | `nf-schema@2.5.1` | 否 | `quay.io` | 参考基线 |
| `nf-core/atacseq` | 基线 | 2.1.2 | `!>=23.04.0` | `nf-schema@2.5.1` | 否 | `quay.io` | 基线 |
| `nf-core/chipseq` | 基线 | 2.1.0 | `!>=23.04.0` | `nf-schema@2.5.1` | 是 | `quay.io` | 基线 |
| **`nf-core/quantms`** | **新增** | **1.2.0** | `!>=23.04.0` | **`nf-validation` (未锁版本)** | **是** | `quay.io` | **P0 严重老旧/运行时冲突** |
| **`nf-core/sarek`** | **新增** | 3.12.0 | `!>=25.10.4` | `nf-schema@2.7.2`, `nf-core-utils@0.4.0`, `nf-fgbio@1.0.0`, `nf-prov@1.7.0` | 否 | `quay.io` | **P0 默认参数被测试配置污染** |
| **`local/wsi_pathology_cohort`** | **新增** | - | **未声明** | 无 | **是** | **缺失** | **P0 启动即 100% 崩溃（路径断链 + 空容器）** |
| **`local/rnasplice`** | **新增** | - | **未声明** | 无 | **是** | **缺失** | **P0 100% 运行时崩溃（多文件传参 + 文件名碰撞）** |
| **`local/cutandrun`** | **新增** | - | **未声明** | 无 | **是** | **缺失** | **P0 数据流断裂（比对与 CallPeak 脱节）** |
| **`local/protein_binder_design`** | **新增** | - | **未声明** | 无 | **是** | **缺失** | **P1 `:latest` 漂移/镜像缺失 + GPU 参数污染 CPU 任务** |

---

## 2. 缺陷根因清单（精确到文件与行号）

### 2.1 `local/wsi_pathology_cohort`
1. **P0 相对路径少一层 `..`（启动即崩溃）**：
   - 位置：`resources/wrappers/workflows/local/wsi_pathology_cohort/wrapper/main.nf` L57–L58
   - 根因：入口运行目录 `${projectDir}` 为 `.../workflows/local/wsi_pathology_cohort/wrapper`，代码中写的 `${projectDir}/../../../modules/local/wsi_tiling/bin/tile_wsi.py` 实际解析到 `workflows/modules/...`（不存在），带 `checkIfExists: true` 会立刻终止执行。正确路径为 `${projectDir}/../../../../modules/local/...`。
2. **P0 空容器字符串 & 缺少 Conda 指令**：
   - 位置：`workflows/local/wsi_pathology_cohort/main.nf` L11、`modules/local/wsi_tiling/main.nf` L6、`modules/local/wsi_stain_features/main.nf` L6
   - 根因：三处均写 `container "${ task.ext.container ?: '' }"`，而 `wrapper/nextflow.config` 未配置任何 `ext.container`，在 `-profile docker` / `-profile singularity` 下必然报错；`COHORT_AGGREGATE_SUMMARIES` 同时缺少 `conda` 指令。
3. **P1 违反 Wrapper 契约 & 语法/版本声明冲突**：
   - `wrapper/main.nf` L8–L16 硬编码了非 `null` 参数默认值，违反 `docs/contracts/wrapper.md` §2（默认值只能存在于 `wrapper/params.json`）。
   - 使用了 Nextflow `>=24.10/25.04` 的 `topic: versions` 语法，却未声明 `manifest.nextflowVersion`，且保留已废弃的 `nextflow.enable.dsl = 2`。

### 2.2 `local/rnasplice`
1. **P0 必崩溃：`SUPPA_PSIPEREVENT` / `SUPPA_DIFFSPLICE` 传入多 `.ioe` 文件列表**：
   - 位置：`resources/wrappers/workflows/local/rnasplice/main.nf` L47–L68、L81–L96
   - 根因：`suppa_event_type` 默认为 `'SE SS MX RI FL'`，`SUPPA_GENERATEEVENTS` 产出 7 个 `.ioe` 文件列表。`ch_events = SUPPA_GENERATEEVENTS.out.events.first()` 将整个列表原样传给 `suppa.py psiPerEvent --ioe-file ${ioe}` 和 `suppa.py diffSplice --input ${events}`。`suppa.py` 仅接受单个 `.ioe` 文件，直接报 `unrecognized arguments` 崩溃。
2. **P0 必崩溃：`SUPPA_DIFFSPLICE` 输入文件名碰撞**：
   - 位置：`resources/wrappers/workflows/local/rnasplice/main.nf` L58–L79 与 `wrapper/nextflow.config`
   - 根因：`cond1` 和 `cond2` 使用相同的 `meta.id`（`run_id`），且 `wrapper/nextflow.config` 未给 `SUPPA_PSIPEREVENT` 设置 `ext.prefix = { "${meta.id}_${meta.cond}" }`，导致两个条件输出同名 `.psi`（`${run_id}.psi`）。不仅在 `publishDir` 互相覆盖，在进入 `SUPPA_DIFFSPLICE` 同时 stage `path(psi1)` 和 `path(psi2)` 时 100% 触发 Nextflow `input file name collision`。
3. **P1 缺少 `RMATS_POST` 统计阶段 & Queue Channel 多次消费**：
   - 当前仅运行 `RMATS_PREP` 产出中间文件 `*.rmats`，缺少 `RMATS_POST` 差异剪接检验表（`*.MATS.JC.txt` 等）。
   - `ch_tx_cond1`、`ch_tx_cond2`、`ch_psi` 被多次消费，违反 DSL2 单消费通道最佳实践。

### 2.3 `local/cutandrun`
1. **P0 数据流断裂（比对与 CallPeak 完全脱节）**：
   - 位置：`resources/wrappers/workflows/local/cutandrun/main.nf` L33–L58
   - 根因：`BOWTIE2_ALIGN` 输出的 `ch_bam` 未传递到任何下游；`SEACR_CALLPEAK` 仅消费 samplesheet 中的 `bedgraph` 列，`MACS2_CALLPEAK` 仅消费 `bam` 列。当用户仅提供 FASTQ 且 `run_align: true` 时，流程只做比对而不执行任何 peak calling。
2. **P1 生信参数逻辑缺陷**：
   - `wrapper/nextflow.config` L7 将双端参数 `--no-mixed --no-discordant -I 10 -X 700` 无条件硬编码给所有样本（包括 `single_end: true`）。
   - `wrapper/params.json` L8 默认 `seacr_norm: "norm"`，在无对照 `ctrl_bedgraph`（阈值模式）下不符合 SEACR 1.3 要求（阈值模式应为 `non`）。
   - `wrapper/main.nf` 对 `ch_rows` 重复消费 3 次。

### 2.4 `nf-core/sarek` (3.12.0)
1. **P0 `wrapper/params.json` 被 `conf/test.config` 污染**：
   - 位置：`resources/wrappers/workflows/nf-core/sarek/wrapper/params.json` L1–L15
   - 根因：包含 `"genome": "testdata.nf-core.sarek"`、`"input": "tests/csv/3.0/fastq_single.csv"`、`"bcftools_header_lines": "tests/config/bcfann_test_header.txt"`（在用户工作目录必然找不到文件）、`"bcftools_annotations": "${params.modules_testdata_base_path}/genomics/sarscov2/illumina/vcf/test2.vcf.gz"`（JSON 中不会展开 `${params...}` 字面量，且语义上是用新冠 VCF 注释人类基因组）。
2. **说明（非缺陷，需保留设计）**：
   - `sarek/modules/nf-core/` 下的 45 个私有模块副本是 `scripts/vendor-pipelines.py` 选择性去重策略（版本冲突时保留 pipeline 私有 pinned copy，避免 HEAD drift）的结果，**不得强行合并**。

### 2.5 `local/protein_binder_design`
1. **P1 GPU 运行选项全局污染 CPU 任务**：
   - 位置：`resources/wrappers/workflows/local/protein_binder_design/wrapper/nextflow.config` L94–L106
   - 根因：`docker.runOptions = '--gpus all -u $(id -u):$(id -g)'` 和 `singularity.runOptions = '--nv'` 写在全局 profile 中，导致纯 CPU 任务（`PROTEIN_METRICS`、`FOLDSEEK_EASYCLUSTER`、`DESIGN_FILTER`）也强制申请 GPU，在无 GPU 节点直接报错。
2. **P1 6 个深度学习模块全部使用 `:latest` 且部分 GHCR 路径不存在官方公开镜像**：
   - 位置：`modules/local/{rfd3,ligandmpnn,boltz2,alphafold3,protenix,chai1}/main.nf`
   - 根因：硬编码 `ghcr.io/<org>/<repo>:latest` 无法保证可复现，且 AlphaFold 3 / Boltz-2 / Chai-1 / LigandMPNN 等在该路径并无官方公开预构建镜像，运行时直接 `manifest unknown / denied`。

### 2.6 `nf-core/quantms` (1.2.0)
1. **P0 版本严重老旧导致 Nextflow 运行时与插件冲突**：
   - 位置：`resources/wrappers/workflows/nf-core/quantms/nextflow.config` L404–L447、`wrapper/main.nf` L12–L36
   - 根因：停留在 2023 年底发布的 `1.2.0`，使用已废弃且未锁版本的 `plugin/nf-validation` 以及旧版 `WorkflowMain.groovy` / `nfcore_external_java_deps.jar`，与全仓库基准 Nextflow `25.10.4`~`26.04.0` + `nf-schema` 不兼容。
2. **P1 核心蛋白质组软件镜像过旧**：
   - `diann:v1.8.1_cv1`、`pyopenms:2.8.0--py38`（Python 3.8 已 EOL）、`pmultiqc:0.0.22/0.0.23`（前后步骤版本不一致）、`sdrf-pipelines:0.0.24`、`bioconductor-msstats:4.8.3`。
3. **P2 Wrapper 参数元数据不准确**：
   - `wrapper/wrapper.yaml` 中 `database` 标为 `kind: option, type: string`（应为 `kind: input, type: fasta`），`input`（`.sdrf.tsv`）标为 `type: csv`。

### 2.7 所有 4 个 `local` Workflow 共性缺失
1. 全部缺失 `docker.registry = 'quay.io'` / `apptainer.registry = 'quay.io'` / `singularity.registry = 'quay.io'`。
2. 全部缺失 `manifest.nextflowVersion` 声明，却混用 `nextflow.enable.dsl = 2` 与 Nextflow 25.04+ 特性（`topic: versions` / `eval()`）。
3. 全部缺失 `wrapper/nextflow.config` 中的保守 `resourceLimits` 保护。

---

## 3. 分阶段详细修复方案

### Phase 1：P0 运行时必崩溃修复

#### 任务 1.1：修复 `local/wsi_pathology_cohort` 及关联 WSI 模块
- **涉及文件**：
  - `resources/wrappers/workflows/local/wsi_pathology_cohort/main.nf`
  - `resources/wrappers/workflows/local/wsi_pathology_cohort/wrapper/main.nf`
  - `resources/wrappers/workflows/local/wsi_pathology_cohort/wrapper/nextflow.config`
  - `resources/wrappers/modules/local/wsi_tiling/main.nf`
  - `resources/wrappers/modules/local/wsi_stain_features/main.nf`
- **具体改动**：
  1. 将 `wrapper/main.nf` L57–L58 的脚本路径修正为 `${projectDir}/../../../../modules/local/wsi_tiling/bin/tile_wsi.py` 与 `${projectDir}/../../../../modules/local/wsi_stain_features/bin/extract_tile_features.py`。
  2. 将 `wrapper/main.nf` L8–L16 的 `params.*` 初始化统一改为 `null`（默认值严格留存在 `wrapper/params.json`），保留参数范围校验逻辑。
  3. `COHORT_AGGREGATE_SUMMARIES` 添加 `conda "conda-forge::python=3.12"` 及默认容器 `docker.io/library/python:3.12-slim`（支持 `task.ext.container` 覆写）。
  4. `WSI_TILING` 和 `WSI_STAIN_FEATURES` 保留 `conda "${moduleDir}/environment.yml"`，并将空默认容器替换为明确的默认容器回退（通过 `task.ext.container` 可覆写，不再返回空字符串 `''`）。
  5. 移除 `nextflow.enable.dsl = 2`，在 `wrapper/nextflow.config` 补充 `manifest.nextflowVersion = '!>=25.04.0'`、容器默认 registry（`quay.io`）和 `resourceLimits`。

#### 任务 1.2：修复 `local/rnasplice` 并补齐 `RMATS_POST`
- **涉及文件**：
  - `resources/wrappers/modules/nf-core/rmats/post/main.nf`（新增，与 `rmats/prep` 同版本容器 `quay.io/biocontainers/rmats:4.3.0--py311hf2f0b74_5`）
  - `resources/wrappers/modules/nf-core/rmats/post/environment.yml`（新增）
  - `resources/wrappers/modules/nf-core/rmats/post/meta.yml`（新增）
  - `resources/wrappers/workflows/local/rnasplice/main.nf`
  - `resources/wrappers/workflows/local/rnasplice/wrapper/main.nf`
  - `resources/wrappers/workflows/local/rnasplice/wrapper/nextflow.config`
  - `resources/wrappers/workflows/local/rnasplice/wrapper/wrapper.yaml`
  - `resources/wrappers/workflows/local/rnasplice/wrapper/params.json`
- **具体改动**：
  1. 在 `local/rnasplice/main.nf` 新增 `SUPPA_MERGE_IOE` process（使用 `community.wave.seqera.io/library/suppa:2.4--2612fcca3884f6bc` 容器），将 `SUPPA_GENERATEEVENTS.out.events` 的多个 `.ioe` 文件去重表头合并为单个 `${prefix}.all_events.ioe`，再传给 `SUPPA_PSIPEREVENT` 与 `SUPPA_DIFFSPLICE`。
  2. 在 `wrapper/nextflow.config` 中为 `SUPPA_PSIPEREVENT` 设置 `ext.prefix = { "${meta.id}_${meta.cond}" }`，彻底消除 `cond1`/`cond2` `.psi` 文件名冲突与覆盖。
  3. 使用 `Channel.value` / `branch` 消除 `ch_tx_cond1`、`ch_tx_cond2`、`ch_psi` 的重复消费。
  4. 补齐 `RMATS_POST` 模块并在 `rnasplice` 中支持可选 `group` 列（`bam_samplesheet` 格式兼容 `sample,bam` 及 `sample,bam,group`）：存在两个条件组时自动执行 `RMATS_PREP -> RMATS_POST` 产出 `*.MATS.JC.txt` 和 `*.MATS.JCEC.txt`；仅提供单组或无 `group` 列时保持向后兼容只跑 `RMATS_PREP`。
  5. 移除 `nextflow.enable.dsl = 2`，补齐 `manifest.nextflowVersion = '!>=25.04.0'`、`quay.io` registry、`resourceLimits`。

#### 任务 1.3：打通 `local/cutandrun` 数据流与参数逻辑
- **涉及文件**：
  - `resources/wrappers/workflows/local/cutandrun/main.nf`
  - `resources/wrappers/workflows/local/cutandrun/wrapper/main.nf`
  - `resources/wrappers/workflows/local/cutandrun/wrapper/nextflow.config`
  - `resources/wrappers/workflows/local/cutandrun/wrapper/wrapper.yaml`
  - `resources/wrappers/workflows/local/cutandrun/wrapper/params.json`
- **具体改动**：
  1. 引入共享树模块 `../../../modules/nf-core/samtools/view/main.nf` 与 `../../../modules/nf-core/bedtools/genomecov/main.nf`。
  2. 打通端到端数据流：
     - `run_align == true` 时：`BOWTIE2_ALIGN` → `SAMTOOLS_VIEW`（过滤未比对 reads `-F 4`，双端加 `-f 2` / MAPQ 过滤）→ 自动生成：
       - **MACS2 通道**：与 samplesheet 直接提供的 `bam` 通道合并，支持通过可选 `control` 列将实验组与 IgG 对照组 BAM 配对后送入 `MACS2_CALLPEAK`；
       - **SEACR 通道**：经 `BEDTOOLS_GENOMECOV`（双端 `-bg -pc`，单端 `-bg`，排序输出 `.bedGraph`）后与 samplesheet 直接提供的 `bedgraph` 通道合并，同样支持可选 `control` 列配对后送入 `SEACR_CALLPEAK`。
  3. `wrapper/nextflow.config` 动态参数化：
     - `BOWTIE2_ALIGN` 的 `ext.args` 按 `meta.single_end` 区分双端（含 `--no-mixed --no-discordant -I 10 -X 700`）与单端（仅 `--end-to-end --very-sensitive --phred33`）。
     - `BEDTOOLS_GENOMECOV` 的 `ext.args` 按 `meta.single_end` 区分 `-bg -pc`（双端）与 `-bg`（单端）。
     - `SEACR_CALLPEAK` 的 `ext.args` 当无对照 bedGraph 时自动强制使用 `non`，有对照时使用 `params.seacr_norm ?: 'norm'`。
  4. `wrapper/main.nf` 使用 `multiMap` 拆分 `ch_rows`，消除重复消费；移除 `nextflow.enable.dsl = 2`，补齐 `manifest.nextflowVersion = '!>=25.04.0'`、`quay.io` registry、`resourceLimits`。

#### 任务 1.4：清理 `nf-core/sarek` 默认参数污染
- **涉及文件**：
  - `resources/wrappers/workflows/nf-core/sarek/wrapper/params.json`
  - `resources/wrappers/workflows/nf-core/sarek/wrapper/wrapper.yaml`
- **具体改动**：
  1. 清理 `wrapper/params.json` 中来自 `conf/test.config` 的测试污染项：将 `input`、`genome`、`fasta`、`igenomes_base`、`bcftools_annotations`、`bcftools_annotations_tbi`、`bcftools_header_lines`、`sentieon_dnascope_model`、`config_profile_name`、`config_profile_description` 置为 `null`；移除 `modules_testdata_base_path`；保留安全的生产默认 `outdir: "results"`、`step: "mapping"`、`tools: null`。
  2. 同步移除 `wrapper/wrapper.yaml` 中仅用于测试的 `modules_testdata_base_path` 参数条目。

---

### Phase 2：P1 版本债务与容器可复现性治理

#### 任务 2.1：加固 `local/protein_binder_design` GPU 隔离与镜像锁定
- **涉及文件**：
  - `resources/wrappers/workflows/local/protein_binder_design/wrapper/nextflow.config`
  - `resources/wrappers/workflows/local/protein_binder_design/wrapper/main.nf`
  - `resources/wrappers/modules/local/{rfd3,ligandmpnn,boltz2,alphafold3,protenix,chai1}/main.nf`
- **具体改动**：
  1. 将 `--gpus all`（Docker）和 `--nv`（Singularity）从全局 `profiles` 移至 6 个 GPU process 的 `containerOptions`（根据 `workflow.containerEngine` 动态返回 `--gpus all` 或 `--nv`），彻底解除对 CPU 任务（`PROTEIN_METRICS`、`FOLDSEEK_EASYCLUSTER`、`DESIGN_FILTER`）的 GPU 依赖。
  2. 6 个 GPU 模块容器声明全部升级为支持 `task.ext.container` 优先覆写，并将 `:latest` 替换为明确锁定版本 tag（避免静默漂移），同时在 `wrapper/nextflow.config` 注释标明需自建/私有托管的受限镜像（如 AlphaFold 3）的覆写方式。
  3. 移除 `nextflow.enable.dsl = 2`，补齐 `manifest.nextflowVersion = '!>=25.04.0'`、`quay.io` registry 和保守 `resourceLimits`。

#### 任务 2.2：治理 `nf-core/quantms`
- **已执行处理（方案 A：升级至活跃上游 `bigbio/quantms@1.10.0`）**：
  - 原 `nf-core/quantms` 仓库已归档于 `1.2.0`，活跃开发已迁移至 `bigbio/quantms`；
  - 已通过 `scripts/vendor-pipelines.py` 重新 vendor `bigbio/quantms@1.10.0`，彻底淘汰 `nf-validation`、`WorkflowMain.groovy`、`nfcore_external_java_deps.jar`、`nextflow.enable.dsl = 2` 及老旧软件镜像；
  - 运行时对齐全仓库基线：`nextflowVersion = '!>=25.10.4'`、`nf-schema@2.5.1`、`quay.io` 默认 registry；
  - 精校 `wrapper/wrapper.yaml`（`input` → `tsv`，`database` → `kind: input, type: fasta`）并保持干净的 `wrapper/params.json`。

---

### Phase 3：P2 工程护栏与 CI 自动化测试

#### 任务 3.1：新增 `tests/test_workflow_integrity.py`
覆盖以下自动化检查项：
1. **Include 与 `${projectDir}` 路径完整性**：扫描全部 `resources/wrappers/workflows/*/*`，验证所有 `include` 目标以及 `file("${projectDir}/...")` 路径 100% 存在。
2. **参数污染守卫**：校验修复后的 `sarek` 及所有 `local` workflow 的 `wrapper/params.json` 不含 `tests/` 相对路径、`testdata.` 或未插值字面量 `${params.`。
3. **Wrapper 契约默认值守卫**：校验 `local` workflow 的 `wrapper/main.nf` 不硬编码非 `null` 的 `params.<name> = <value>`。
4. **运行时与容器规范守卫**：校验 4 个 `local` workflow：
   - 不包含 `nextflow.enable.dsl`；
   - 包含 `manifest` 中的 `nextflowVersion`；
   - 配置了 `docker.registry = 'quay.io'` 与 `resourceLimits`；
   - 关联 local 模块不含空字符串回退 `?: ''`；
   - `protein_binder_design` 全局 `docker.runOptions` 不含 `--gpus all`。
5. **专项防回归断言**：
   - `rnasplice` 包含 `SUPPA_MERGE_IOE`、`RMATS_POST` 以及 `SUPPA_PSIPEREVENT` 的 `ext.prefix` 区分；
   - `cutandrun` 将 `BOWTIE2_ALIGN.out.bam` 接入 `SAMTOOLS_VIEW` → `BEDTOOLS_GENOMECOV` / `MACS2_CALLPEAK`，且 `BOWTIE2_ALIGN` 区分 `meta.single_end`。

#### 任务 3.2：接入 CI
- 将 `tests/test_workflow_integrity.py` 纳入 `.github/workflows/package-checks.yml` 执行清单。

---

## 4. 验收标准（Definition of Done）

所有阶段完成后，必须 100% 满足下表全部标准方可验收通过：

| 编号 | 验收维度 | 量化验收标准 | 验证命令 / 方式 |
| :--- | :--- | :--- | :--- |
| **AC-1** | 路径与依赖闭环 | 全仓库 14 个 workflow 的全部 `include` 与 `${projectDir}` 脚本路径 0 断链；`wsi_pathology_cohort` 3 个 Python 脚本路径均可解析 | `python3 -m pytest tests/test_workflow_integrity.py` |
| **AC-2** | `rnasplice` 数据流与无碰撞 | `SUPPA_GENERATEEVENTS` 输出经 `SUPPA_MERGE_IOE` 合并为单文件；`SUPPA_PSIPEREVENT` 配置 `ext.prefix = { "${meta.id}_${meta.cond}" }`；`RMATS_POST` 模块就位并接入流程；无 queue channel 重复消费 | `python3 -m pytest tests/test_workflow_integrity.py` + 代码审查 |
| **AC-3** | `cutandrun` 端到端闭环 | `BOWTIE2_ALIGN.out.bam` 经 `SAMTOOLS_VIEW` 自动流向 `MACS2_CALLPEAK` 与 `BEDTOOLS_GENOMECOV -> SEACR_CALLPEAK`；双端/单端参数分离；SEACR 无对照模式自动使用 `non` | `python3 -m pytest tests/test_workflow_integrity.py` + 代码审查 |
| **AC-4** | `sarek` & `quantms` 契约合规 | `sarek/wrapper/params.json` 0 测试污染项（无 `tests/`、`testdata.`、`${params.`）；`quantms` 完成方案 A 升级（或方案 B 契约/兼容声明修复）；`wrapper.yaml` 与 `params.json` 100% 通过契约校验 | `node --test tests/contracts.test.mjs` |
| **AC-5** | 容器与运行时规范 | 4/4 `local` workflow 移除 `nextflow.enable.dsl = 2`、声明 `manifest.nextflowVersion`、配置 `quay.io` registry 与 `resourceLimits`；0 空默认容器；`protein_binder_design` CPU 任务不挂载 `--gpus all` 且 6 个 GPU 模块支持 `ext.container` 覆写并锁定非 `:latest` 版本 | `python3 -m pytest tests/test_workflow_integrity.py` |
| **AC-6** | 全量回归 0 破坏 | 既有契约与 wrapper 单元测试全量通过，0 新增失败 | `node --test tests/contracts.test.mjs && python3 -m pytest tests/test_p3b_wrappers.py tests/test_protein_design_wrappers.py tests/test_protein_design_composites.py tests/test_protein_design_extra_modules.py tests/test_protein_design_protenix_chai1.py tests/test_workflow_integrity.py` |

---

## 5. 执行顺序与回滚边界

1. **Step 1**：Phase 1（`wsi_pathology_cohort` → `rnasplice` → `cutandrun` → `sarek`），每完成一个 workflow 即做静态路径与契约校验。
2. **Step 2**：Phase 2（`protein_binder_design` → `quantms` 按选定方案 A/B 执行）。
3. **Step 3**：Phase 3（编写 `tests/test_workflow_integrity.py`、接入 CI、运行 AC-1 至 AC-6 全量验证）。
4. **回滚边界**：各 workflow 改动互相独立，均可在单个 workflow 目录维度独立回滚，不修改基线 8 个成熟 nf-core workflow 的运行逻辑。
