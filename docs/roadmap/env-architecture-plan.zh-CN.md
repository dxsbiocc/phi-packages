# Phi 环境架构升级方案（第一性原理重估与实施总纲）

日期：2026-12-10  
状态：已重估并进入分仓库实施（`phi-packages` & `Phi` 分支：`feat/env-architecture`）  
关联文档：[组学插件架构修复方案](plugin-architecture-remediation.zh-CN.md)、[官方软件源发布](../publishing.md)

---

## 1. 第一性原理重估：4 条不可妥协的物理事实

在设计环境体系前，先剥离历史惯性，回到四个底层物理约束：

1. **插件只做下游分析，不需要 bioconda**
   - 实测仓库全部 23 个环境（20 Python + 3 R）：bioconda 仅出现在 5 个下游库环境中，且上游均有官方二进制渠道（PyPI wheel、Bioconductor 官方 Windows/macOS 二进制）；真正不可替代 bioconda 的只有上游多进程 Nextflow wrapper（Windows 上本就不适合跑百 GB FASTQ / 32GB 索引，直接禁用即可）。
2. **绝不复用用户本机 Python / R，也绝不把 Python 与 R 用 conda 揉进同一个 prefix**
   - 生信用户的宿主机环境普遍混杂 Anaconda、Homebrew、旧版 R、个人 `.Rprofile` 与 `~/.local/lib`，允许复用本机环境会直接架空锁文件、引发 90% 的环境工单。
   - 若用 conda 强行把 Python 和 R 塞进同一 prefix，会同时丧失 Windows 原生支持与 `uv` 秒级安装优势。正确做法是**逻辑统一为 1 个基础环境，物理底层按语言生态各自托管**。
3. **复杂度必须全部锁死在 CI，用户端只做纯 I/O**
   - 依赖解析、版本冲突检查、全量 200+ R 包的 C ABI `loadNamespace` 验证（如 `Matrix` 与 `irlba`）、macOS Mach-O 重定位与签名、Windows 便携版 R 打包，全部在 CI 真机完成。
   - 用户端只做：`下载 → 流式 sha256 校验 → 解压 → 建联接/同步 → 根包快速校验`。
4. **按需触发 + 全程静默 + 顶部状态栏透明反馈**
   - 首次启动应用**零弹窗、零探测本机环境、不预装运行时**；
   - 直到用户安装或首次调用对应插件/Notebook 时按需触发，全程无安装向导、无管理员弹窗；
   - 进度统一展示在**顶部状态栏**（与下载更新同款 pill），完成后（成功或失败）通过消息通知（`AppSnackbarCard`）提示用户。

---

## 2. 目标架构总览

### 2.1 全平台后端矩阵

| 平台 | Python 环境 | R 环境 | Nextflow wrapper |
| --- | --- | --- | --- |
| `win32-x64` (`win-x64`) | `uv`（Python 3.14 PyPI wheel + 补洞） | `phi-r`（P3M 快照 + 冻结 Bioc + 补洞） | **禁用**（不注册工具，不下载 Java/Nextflow） |
| `darwin-arm64` | `uv`（Python 3.14） | `phi-r` | 保留 |
| `darwin-x64` | **退场**（声明 `darwin-x64.unavailable.json`，上游 cp314 科学计算 wheel 已停止提供 `macosx_x86_64`） | `phi-r` | 保留 |
| `linux-x64` | `uv`（Python 3.14） | `conda`（沿用现有锁） | 保留 |

### 2.2 逻辑统一的内置基础环境：`phi:base@1`

基于仓库全部 20 个 Python 环境与 3 个 R 环境的实际依赖频次统计，将 **16 个轻量 Python 插件** 与通用 R/办公文档/Notebook 能力全部收敛到 **1 个逻辑基础环境 `phi:base@1`**，底层按语言独立物化、互不阻塞：

```text
~/.phi/envs/phi-base/                  # 对外统一为 1 个内置基础环境（逻辑一体）
├── venv/                              # 由 uv 物化（~90MB，全 4 平台，~10 秒就绪）
│   ├── 科学计算（覆盖 16/20 插件）：numpy, pandas, scipy, scikit-learn, statsmodels, matplotlib, seaborn
│   ├── Notebook 内核协议（~3MB）：ipykernel, nbformat, nbclient（不装 Web 版 jupyterlab）
│   └── 高频办公文档（<10MB，全 wheel）：openpyxl (Excel), python-docx (Word), python-pptx (PPT), pypdf + pdfplumber (PDF)
└── lib/                               # 由 phi-r 物化（R 4.5.3，首次用到 R 时按需补齐）
    └── tidyverse, patchwork, ggrepel, RColorBrewer, scales, ragg, jsonlite, IRkernel
        （survival / MASS / Matrix 由 R 4.5.3 推荐包自带）
```

### 2.3 独立专用环境（避免重型/易冲突栈污染底座）

仅将依赖树极重或含重型 C++/Rust 编译依赖的专用栈拆为独立环境，底层仍共享缓存与包存储：

- **Python 专用环境（6 个，加上 `phi:base@1` 共 7 个 Python 3.14 `uv` 锁定环境）**：
  1. `single-cell`（`scanpy`, `anndata`, `numba`, `leidenalg`, `harmonypy<0.2.0`；纯 PyPI）
  2. `spatial-transcriptomics`（`squidpy`, `spatialdata`, `scanpy<1.13`；纯 Python 包 `docrep` 走 `pypi-gapfill`）
  3. `single-cell-atac`（`snapatac2`, `scanpy`；`darwin-x64` 与 `win-x64` 标不可用，Windows 替代路线 `signac`；`cykhash`、`hmmlearn`、`macs3` 走 `pypi-gapfill`）
  4. `drug-discovery`（`rdkit`；纯 PyPI）
  5. `computational-pathology`（`anndata`, `pydicom`, `tifffile`, `wsidicom`；纯 PyPI）
  6. `protein-design`（`biotite`, `biotraj`；`biotraj` 走 `pypi-gapfill`）
- **R 专用环境（全部共享 1 个 R 4.5.3 运行时 + 1 个只读 Store，独立 `libPath` 建目录仅 15ms、0 额外磁盘）**：
  1. `visualization`（`ComplexHeatmap`, `ggtree`, `sf`, 8 个纯 R GitHub 包 + `gghalves` Archive 源码）
  2. `single-cell-seurat`（`Seurat`, `SeuratObject`, `SingleCellExperiment`, `sctransform`, `ComplexHeatmap`）
  3. `chromatin-profiling`（`DiffBind`, `csaw`, `ChIPseeker`, `DESeq2`, `edgeR`, `GenomicRanges`, `txdbmaker`）
  4. `bulk-rna-de`（后续从 `local/differential-expression` 迁出：`DESeq2`, `edgeR`, `limma`）

---

## 3. R 环境与制品分发规范

### 3.1 R 环境核心模型：1 个固定三元组 + 共享 Store + 独立 `libPath`

- **全局唯一固定三元组**：`(R 4.5.3, 已冻结的 Bioconductor 3.22, P3M CRAN 快照 @2026-12-01)`。严禁引用可变的 `cloud.r-project.org` 或当前活跃 Bioc release；每年随冻结 release 主动整体升级一次。
- **跨插件 100% 复用与零冲突**：任意两个 R 插件对同一包版本完全一致，解压进全局只读 `~/.phi/store/r/4.5/<pkg>/<ver>-<sha8>/`，各环境在 `~/.phi/envs/<env-id>/lib/` 下建 Windows Junction（免管理员权限）或 macOS Symlink，同时绕开 Windows DLL 文件锁。
- **强制隔离启动**：`R_LIBS=<env>/lib`，清空 `R_LIBS_USER`、`R_LIBS_SITE`、`R_PROFILE`、`R_PROFILE_USER`、`R_ENVIRON`、`R_ENVIRON_USER`，macOS 固定 `LC_CTYPE=en_US.UTF-8`。

### 3.2 不可变制品源：`https://dl.omicsagent.cn/`

大体积二进制与补洞包不进 Git 仓库，统一托管于 `dl.omicsagent.cn`（带版本号路径配 `Cache-Control: public, max-age=31536000, immutable` 与 `Accept-Ranges: bytes`；GitHub Releases 作为 `urls` 数组兜底）：

```text
https://dl.omicsagent.cn/
├── tools/micromamba/<ver>/micromamba-<platform>.tar.bz2   # 按需拉取（Windows 永不拉取）
├── runtimes/r/4.5.3/
│   ├── r-4.5.3-win-x64.zip                                # CI 预打包便携版 R
│   └── r-4.5.3-darwin-arm64.tar.gz                        # CI 预重定位 + 签名版 R
├── r-gapfill/bin/{windows,macosx/big-sur-arm64}/contrib/4.5/
└── pypi-gapfill/
    ├── index.html                                         # PEP 503 find-links 索引（含 sha256）
    ├── docrep-0.3.2-py3-none-any.whl                      # spatial-transcriptomics
    ├── biotraj-1.2.2-cp314-cp314-{manylinux,macosx_arm64,win_amd64}.whl   # protein-design
    └── {cykhash-2.0.1,hmmlearn-0.3.3,macs3-3.0.3}-cp314-cp314-{manylinux,macosx_arm64}.whl  # single-cell-atac
```

### 3.3 Phi 主应用工具分发策略（内嵌 vs 按需拉取）

| 组件 | 体积 | 分发策略 | 第一性原理依据 |
| --- | --- | --- | --- |
| **`uv`** | ~15MB 压缩 | **随应用内嵌分发** | 全 4 平台 100% Python 用户必用；随应用一起签名/公证，零引导失败面、避开杀软拦截 |
| **`micromamba`** | ~5MB 压缩 | **按需拉取（`dl.omicsagent.cn/tools/` 为主源，`micro.mamba.pm` 兜底，同一 `sha256`）** | Windows 使用率 0%；macOS 仅 Nextflow wrapper 需要；Linux 仅 R/wrapper 需要 |
| **`phi-r` 安装器** | 0（纯 TS） | **内置在主应用进程** | 用户端纯 I/O，复用 Node 原生 `crypto`/`stream`，零新增二进制签名成本 |
| **R / Python 运行时** | ~100MB / ~30MB | **首次需要时按锁按需下载** | 缓存于 `~/.phi/runtimes/`，不撑大应用安装包，升级应用不重复下载 |

---

## 4. 实施状态与后续里程碑

### 4.1 已完成落地（`feat/env-architecture` 分支）

| 仓库 | Commit | 已完成项 |
| --- | --- | --- |
| **`phi-packages`** | `46e108fb` | 1. 正式化 `scripts/phi-r/{r-lock.R,verify.R}`（强制不可变 P3M 快照、双模式校验、`dl.omicsagent.cn` 运行时与补洞支持）；<br>2. 新增 `.github/workflows/build-env-artifacts.yml`（真机预打包 R 4.5.3 与 `docrep` wheel）；<br>3. 为 `visualization`、`single-cell-seurat`、`chromatin-profiling` 生成统一三元组 `r.yaml` + `tests/phi-r-specs.test.mjs`；<br>4. 新增 `scripts/phi-uv/generate-uv-specs.mjs`，生成 20 个 Python `pyproject.toml`、18 个全平台 `uv.lock`、`single-cell-atac/win-x64.unavailable.json` + `tests/phi-uv-specs.test.mjs`；<br>5. 新增跨平台 CI 校验 `.github/workflows/env-matrix-check.yml`。 |
| **`Phi` 主仓库** | `1c5b8260` | 1. `paths.ts` 新增内嵌 `uv` 路径解析与 `dl.omicsagent.cn` 常量；<br>2. 新增 `phi-r.ts` 安装器（共享 R 运行时 + 共享 Store + 独立 `libPath` + 流式 sha256 + 并发去重 + 原子切换失败自动回滚 + 全量 R 隔离变量）；<br>3. 新增 `uv.ts` 安装器（`--relocatable` + `--require-hashes --only-binary :all:` + 宿主机变量清理 + 镜像剥离 + 原子回滚）；<br>4. 新增 `backend-dispatch.ts` 统一分派器（`unavailable` / `uv` / `phi-r` / `conda`）；<br>5. 打通 `IPC.environment.setupProgress` + `envSetupStore.ts` + 顶部状态栏 `EnvSetupTopBarIndicator.tsx` + 完成消息提示；<br>6. 10 条单元测试 + 双端 `tsc` + `check:architecture` 全部通过。 |

### 4.2 下一步待办

1. **沉淀 `phi:base@1` 规格并收敛 16 个轻量插件**：在 `phi-packages` 定义 `phi:base@1` 的 `pyproject.toml`（含科学计算 + 办公文档 + `ipykernel`/`nbformat`/`nbclient`）与 `r.yaml`（`tidyverse` + `IRkernel` + `ragg` + `jsonlite`），将 16 个轻量插件改为直接绑定 `phi:base@1`。
2. **同步预打包制品到 `dl.omicsagent.cn`**：触发 `Build Env Artifacts` workflow，上传便携版 R 4.5.3（`win-x64` / `darwin-arm64`）、R 补洞包（`restfulr` / `ggiraph`）与 `docrep` wheel，随后生成 3 个 R 环境的 `r.lock.json` 与 `spatial-transcriptomics` 的 `uv.lock`。
3. **主仓库接入 `ensure.ts` 主流程与打包脚本（含 WSL2 退场验收）**：
   - 将 `ensureModernBackendEnvironment()` 挂入主流程；
   - Electron 打包脚本内嵌 `uv`，并将 `micromamba` 改为按需拉取（`dl.omicsagent.cn` 主源 + `micro.mamba.pm` 兜底）；
   - Windows 上禁用 Nextflow wrapper 注册；
   - **强制验收标准（防遗漏）**：`ensure.ts` 正式切到 `backend-dispatch.ts` 时，必须**一并移除 `src/main/agent/envs/platform.ts` 中的 `resolveManagedLockPlatform()` WSL2 自动回退路径及不再使用的 WSL2 环境构建代码**，并由单测断言 Windows 缺锁时返回 `unavailable`（附替代路线）而非静默回退 WSL2。
