# Phi 环境架构升级实施计划（第一性原理版）

日期：2026-12-10
状态：执行中
关联文档：[组学插件架构修复方案](plugin-architecture-remediation.zh-CN.md)、[官方软件源发布](../publishing.md)

---

## 1. 第一性原理与核心决策

### 1.1 按技术栈选择后端（切断伪需求）

插件做的是**下游分析**，不需要 bioconda；bioconda 仅存在于上游 Nextflow wrapper 中。

| 平台 | Python 环境 | R 环境 | Nextflow wrapper |
| --- | --- | --- | --- |
| `win-x64` | `uv`（PyPI wheel + 补洞） | `phi-r`（CRAN P3M 快照 + 冻结 Bioc + 补洞） | **禁用**（不注册工具） |
| `darwin-arm64` / `darwin-x64` | `uv` | `phi-r` | 保留 |
| `linux-x64` | `uv` | `conda`（沿用现有锁） | 保留 |

### 1.2 R 环境核心模型：1 个运行时 + 1 个只读 Store + 多个独立 `libPath`

- **唯一固定三元组**：全生态统一钉死 `(R 4.5.3, 已冻结的 Bioconductor 3.22, P3M CRAN 快照 @2026-12-01)`。每年随 Bioconductor 冻结 release 主动整体升级一次。
- **跨插件 100% 复用**：任意两个插件对同一个 R 包的版本完全一致，下载解压一次进全局只读 Store。
- **零成本多环境隔离**：每个环境拥有独立 `libPath`，目录内全是指向 Store 的 Windows Junction（免管理员权限）或 macOS Symlink（建目录耗时 ~15ms，额外磁盘占用为 0），兼顾按需下载、依赖边界与绕开 Windows DLL 文件锁。

```text
~/.phi/
├── runtimes/r/4.5.3/                  # CI 预打包的便携版 R，解压即用
├── store/r/4.5/                       # 全局只读包存储（所有 R 环境共享）
│   └── <pkg>/<ver>-<sha8>/
└── envs/<env-id>/lib/                 # 独立 libPath（Junction / Symlink → store）
```

- **复杂度全部留在 CI**：依赖解析、版本冲突检查、全量 200+ 包的 `loadNamespace` ABI 验证、macOS Mach-O 重定位与签名、Windows 便携版 R 打包，全部在 CI 真机完成。用户机器只做纯 I/O：**下载 → 校验 sha256 → 解压 → 建联接 → 根包快速校验**（冷安装目标 ≤ 20 秒）。

### 1.3 制品分发规范：`https://dl.omicsagent.cn/`

大体积二进制与补洞包不进 Git 仓库，统一托管于 `dl.omicsagent.cn`（不可变路径配 `Cache-Control: public, max-age=31536000, immutable`，开启 `Accept-Ranges: bytes` 支持断点续传；GitHub Releases 作为 `urls` 数组第二位兜底）：

```text
https://dl.omicsagent.cn/
├── tools/                             # 按需拉取的引导工具
│   └── micromamba/<ver>/micromamba-<platform>.tar.bz2
├── runtimes/
│   └── r/4.5.3/
│       ├── r-4.5.3-win-x64.zip
│       └── r-4.5.3-darwin-arm64.tar.gz
├── r-gapfill/                         # R 补洞仓库（标准 CRAN 目录结构，仅个位数包）
│   └── bin/
│       ├── windows/contrib/4.5/
│       └── macosx/big-sur-arm64/contrib/4.5/
└── pypi-gapfill/                      # Python 补洞 wheel（find-links 目录）
    └── docrep-0.3.2-py3-none-any.whl
```

### 1.4 Phi 主应用的工具分发策略（内嵌 vs 按需拉取）

| 组件 | 体积 | 策略 | 第一性原理依据 |
| --- | --- | --- | --- |
| **`uv`** | ~15MB 压缩 | **随应用内嵌分发** | 4 个平台 100% 用户安装 Python 插件必用；随主应用一起代码签名/公证，零外网引导失败面、避开杀软拦截 |
| **`micromamba`** | ~5MB 压缩 | **改为按需从 `dl.omicsagent.cn/tools/` 拉取** | Windows 使用率为 0%；macOS 仅在调用 Nextflow wrapper 时需要；Linux 仅在 R/wrapper 时需要，无需全量内嵌 |
| **`phi-r` 安装器** | 0（纯 TS） | **内置在主应用 utility process** | 用户端只有下载/校验/解压/建联接，复用 Node 原生 `crypto`/`zlib` 与现有下载器，不引入新二进制和签名成本 |
| **R 运行时 / Python 解释器** | 80–120MB / ~30MB | **首次需要时按锁从 `dl.omicsagent.cn` 按需下载** | 体积大且版本随锁演进，缓存于 `~/.phi/runtimes/`，卸载/升级应用不重复下载 |

**运行时选择与安装交互策略（绝不询问用户复用本机环境）**：
- **首次启动零弹窗、零探测、不预装**：不扫描/不推荐用户本机 Python/R，也不在启动时预先下载两个运行时。
- **按需触发 + 全程静默免交互**：直到用户首次安装或调用对应技术栈的插件时，才自动拉取该运行时与插件环境（零安装向导、零管理员弹窗）。
- **顶部状态栏进度 + 完成消息提示**：安装进度统一在**顶部状态栏**展示（类似应用下载更新状态），完成后（成功或失败）通过消息通知提示用户（失败时支持重试）。
- **插件执行 100% 强制使用 PHI 托管环境**：彻底杜绝本机 Anaconda、旧版 R、`.Rprofile`、用户库污染导致的环境故障。
- **高级用户口子隔离**：如后续需要支持用户自带内核，仅作为“自由 Notebook 额外可选内核”放在高级设置中，**绝不替代插件的锁定运行环境**。

---

## 2. `phi-packages` 仓库分步实施计划

### Step 1：正式化 `phi-r` 解析与验证工具链（`scripts/phi-r/`）
- 从 `prototypes/phi-r/` 迁移并重构为生产代码 `scripts/phi-r/`（`r-lock.R`、`verify.R`、`build-runtime.mjs`）。
- **关键升级**：
  1. CRAN 默认源从可变的 `cloud.r-project.org` 切换为不可变的 **P3M 日期快照**（`https://packagemanager.posit.co/cran/<YYYY-MM-DD>`）；
  2. Bioconductor 仅允许已冻结 release（当前钉死 `3.22`）；
  3. 支持 `r-gapfill`（`https://dl.omicsagent.cn/r-gapfill`）作为缺口二进制回退源；
  4. `r.lock.json` 的 `runtime` 字段指向 `dl.omicsagent.cn/runtimes/r/4.5.3/...` 预打包归档；
  5. 校验分两档：CI 模式全量 `loadNamespace`（捕获 Matrix/irlba 类 C ABI 冲突）；用户端模式仅校验 sha256 + 根包 `loadNamespace`。
- **验收**：对 `visualization` 生成 `r.lock.json`，不含任何 `cloud.r-project.org` 地址，两次生成逐字节一致。

### Step 2：CI 预打包流水线（R 运行时 + 补洞包）
- 新增 `.github/workflows/build-env-artifacts.yml`（手动/tag 触发）：
  - `macos-14` runner：展开 CRAN `R-4.5.3-arm64.pkg`，改写文本与 Mach-O 加载命令为相对路径并 ad-hoc 重签名，验证 `lsof` 无系统 R 镜像，打包 `r-4.5.3-darwin-arm64.tar.gz` 并输出 sha256。
  - `windows-latest` runner：静默安装 CRAN `R-4.5.3-win.exe` 到临时目录，清理卸载记录，验证便携运行，打包 `r-4.5.3-win-x64.zip` 并输出 sha256。
  - 预构建补洞包：`restfulr`（win-x64）、`ggiraph`（darwin-arm64）、`docrep`（pure-python wheel），生成 `PACKAGES` 索引与 sha256 清单，上传 Release 供同步至 `dl.omicsagent.cn`。

### Step 3：全量 R 环境迁移至 `phi-r` 锁
- 为所有含 R 环境的插件生成 `r.yaml` 与 `r.lock.json`（均锚定 `R 4.5.3 + Bioc 3.22 + P3M@2026-12-01`）：
  - `visualization`
  - `single-cell`（`single-cell-seurat`）
  - `chromatin-profiling`
  - `bulk-rna-seq`（承载从 `local/differential-expression` 迁出的 `DESeq2`/`edgeR`/`limma` 模块）
- 保留 `linux-x64` 的 `conda` 锁，移除 Windows/macOS 的 conda R 锁。
- 新增静态测试：断言所有 `r.lock.json` 均使用不可变源、无 `cloud.r-project.org`、无 bioconda。

### Step 4：Python 环境全面切换至 `uv` 后端
- 为全部 18+ 个 Python 环境生成 `pyproject.toml`、`uv.lock`、`python.json`（单锁覆盖 4 平台，`no-build = true`）。
- 清除 Python 环境中的 bioconda 依赖（如 `scrublet` 改用 `scanpy.pp.scrublet`；`docrep` 走 `pypi-gapfill`）。
- `single-cell-atac` 在 `win-x64` 生成 `win-x64.unavailable.json`（标注 `snapatac2` 无 Windows wheel，替代路线为 Signac）。
- 新增 CI 校验：`uv lock --check` 与按平台下载体积预算检查。

### Step 5：契约校验与跨平台 CI 矩阵
- 更新 `tests/contracts.test.mjs`：支持 `backend: uv | phi-r | conda`、`win-x64`、锁或 `unavailable.json` 二选一。
- 新增跨平台验证作业（`windows-latest` / `macos-14` / `ubuntu-latest`）：按锁物化环境并跑通冒烟测试。

---

## 3. Phi 主仓库（客户端）改动清单

以下改动在 Phi 主仓库配合实施，与 `phi-packages` 侧的锁文件格式对齐：

1. **工具分发调整**：
   - 应用构建脚本内嵌 `uv`（4 平台随安装包签名分发）；
   - 移除 `micromamba` 内嵌，改为按需从 `dl.omicsagent.cn/tools/micromamba/` 下载并校验 sha256（Windows 永不触发）。
2. **平台表与后端分派（Environment 契约 1.4.0）**：
   - `currentPlatform` 放开 `win-x64`；
   - 根据 `backend: uv | phi-r | conda` 分派对应安装器；
   - 支持 `<platform>.unavailable.json`，在 UI 与 agent 侧显式展示不可用原因与替代路线。
3. **新增 `uv` 安装器**：
   - 按 `python.json` 下载校验 `python-build-standalone` → 创建 venv → `uv pip sync --require-hashes --only-binary :all:` → 置为只读；
   - 支持 PyPI 镜像配置（默认国内镜像 + 官方回退）。
4. **新增 `phi-r` 安装器（TypeScript utility process）**：
   - 按 `r.lock.json` 下载校验 `dl.omicsagent.cn` 预打包 R 运行时并解压到 `~/.phi/runtimes/r/<ver>-<sha8>/`；
   - 并行下载包 → 校验 sha256 → 解压到 `~/.phi/store/r/<minor>/<pkg>/<ver>-<sha8>/`；
   - 在 `~/.phi/envs/<env-id>/lib/` 建 Windows Junction / macOS Symlink → 拓扑序安装纯 R 源码包 → 根包 `loadNamespace` 快速校验 → 原子切换目录。
5. **强隔离启动参数**：
   - Python：`PYTHONUTF8=1`、`PYTHONIOENCODING=utf-8`；
   - R：`--no-environ --no-site-file --no-init-file`，设置 `R_LIBS=<env>/lib`、`R_LIBS_USER=""`、`R_LIBS_SITE=""`、`LC_CTYPE=en_US.UTF-8`、`RHOME=<runtime>`。
6. **Windows 禁用 Nextflow wrapper**：
   - `wrapper.yaml` 读取 `platforms`，在 `win-x64` 上不注册 Nextflow wrapper 工具，跳过带平台条件的 `dependsOn`（不下载 Java/Nextflow）。
