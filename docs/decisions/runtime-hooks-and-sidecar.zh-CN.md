# ADR: Phi 运行时 Hooks 与交互式 Sidecar 协议（草案）

- **状态**: Proposed (Draft)
- **日期**: 2026-12-12
- **范围**: Phi Desktop / Agent Runtime 与 `phi-packages` 插件生态

## 1. 背景与目标

`phi-packages` 目前已通过 `phikit`、`compute-preflight` 与 MCP Runtime 提供了确定性的参数校验、密钥脱敏和资源预算控制。但在多步骤生信分析中，仍存在两类平台级能力需要由 Phi 运行时统一承载，而不是依赖单个 Skill 在提示词中口头约束：

1. **自动溯源审计（Automatic Provenance）**：每次工具执行、文件读写和外部查询都应自动沉淀不可伪造的血缘记录，避免遗漏参数、版本或输入哈希。
2. **重型交互式视图（Interactive Sidecar）**：3D 蛋白结构（PDBe Mol*）、单细胞降维图谱、空间转录组切片和基因组浏览器无法仅靠静态 PNG 完整交互，需要受控的本地 Sidecar 协议。

## 2. 决策一：`PostToolUse` 自动溯源 Hook

### 2.1 触发时机与存储路径

Phi 运行时在每次工具调用（包括本地命令、Python/R 脚本执行、MCP 工具调用）完成后触发 `PostToolUse` Hook，并将一条结构化 JSON 追加写入工作区根目录下的：

```text
.phi/audit_lineage.jsonl
```

### 2.2 记录契约（Lineage Record Schema）

```json
{
  "schema_version": "1.0",
  "timestamp_utc": "2026-12-12T08:00:00Z",
  "session_id": "sess_01",
  "tool_name": "mcp:protein-structure/alphafold_get_prediction",
  "status": "ok",
  "duration_ms": 412,
  "inputs_redacted": { "uniprot_accession": "P04637" },
  "input_files": [
    { "path": "data/query.pdb", "size_bytes": 148200, "sha256": "..." }
  ],
  "output_files": [
    { "path": "results/summary.tsv", "size_bytes": 4210, "sha256": "..." }
  ],
  "environment": { "platform": "darwin-arm64", "plugin": "protein-design" }
}
```

### 2.3 安全与性能护栏

- **强制先脱敏后落盘**：所有 `inputs_redacted`、错误摘要与环境变量引用在写入 `.phi/audit_lineage.jsonl` 前必须经过 `redactSecrets`（TypeScript）/ `phikit.redact.redact_secrets`（Python）同构脱敏；绝不记录原始 API Key、Bearer Token 或密码。
- **流式哈希与大文件上限**：计算 `sha256` 必须采用分块流式读取；当单文件超过 `PHI_HASH_MAX_BYTES`（默认 `536870912`，即 512 MiB）时，跳过全量哈希并记录 `"sha256": null, "hash_skipped_reason": "exceeds_max_bytes"`，避免阻塞 BAM/FASTQ/H5AD 等超大组学文件。
- **故障隔离**：Hook 写入失败仅记录 stderr warning，不阻断主任务返回。

## 3. 决策二：重型交互式视图 `Sidecar` 协议

### 3.1 声明文件（`sidecar.json`）

支持交互式视图的插件或工具可在输出目录生成 `sidecar.json` 清单，由 Phi Desktop 检测到后在侧边栏安全渲染：

```json
{
  "schema_version": "1.0",
  "viewer_type": "pdbe-molstar",
  "title": "TP53 AlphaFold Structure (P04637)",
  "primary_asset": {
    "path": "structures/AF-P04637-F1-model_v4.cif",
    "format": "mmcif",
    "sha256": "..."
  },
  "overlays": [
    { "type": "plddt_confidence", "source": "structures/AF-P04637-F1-confidence_v4.json" }
  ],
  "fallback_static_preview": "figures/tp53_structure.png",
  "readonly": true
}
```

### 3.2 首批支持视图类型

| `viewer_type` | 适用场景 | 底层数据格式 | 静态降级 |
| --- | --- | --- | --- |
| `pdbe-molstar` | 3D 蛋白结构、结合口袋、结构比对 | `.cif`, `.pdb`, `.bcif` | PNG 渲染图 |
| `single-cell-explorer` | UMAP/t-SNE 细胞亚群与基因表达叠加 | `.h5ad` 索引切片 / `.parquet` | 静态 UMAP PNG |
| `spatial-viewer` | 空间转录组组织切片与表达热图 | OME-TIFF / `.zarr` + 坐标表 | 静态组织叠加 PNG |
| `genome-tracks` | 非编码调控区、cCRE 与保守性轨 | `.bed`, `.bigWig`, `.vcf.gz` | 静态区间轨图 |

### 3.3 安全边界

- **本地只读沙箱**：Sidecar 视图仅允许读取当前工作区目录内由 `sidecar.json` 显式声明的相对路径，拒绝 `..` 路径穿越与外部网络任意脚本注入。
- **优雅降级**：在纯 CLI / 无头环境中，工具仍须产出 `fallback_static_preview` 或结构化汇总表，确保无 UI 时工作流完整可用。

## 4. 后续实施路径

1. 在 Phi Desktop 主仓库实现 `PostToolUse` 监听器和 `.phi/audit_lineage.jsonl` 轮转策略。
2. 在 `phi-packages` 插件测试中增加 `sidecar.json` Schema 校验用例。
3. 首批在 `protein-structure` 与 `single-cell` 插件中接入 `pdbe-molstar` 和 `single-cell-explorer` 视图清单输出。
