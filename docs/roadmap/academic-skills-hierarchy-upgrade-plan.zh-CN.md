# 科研与论文工作流技能架构升级计划

- **版本**：3.1.0（经 19 轮对抗审查定稿；移除组学分析扩展与 Zotero 同步项，采用手稿技能 4 合 2 方案）
- **日期**：2026-12-16
- **状态**：终稿（Ready for Execution）
- **适用仓库**：`dxsbiocc/phi-packages`
- **关联契约**：`docs/contracts/skill.md` (1.2.0)、`docs/contracts/plugin.md` (1.1.1)、`docs/contracts/execution.md` (1.0.0)、`docs/contracts/package.md` (1.4.0)

---

## 1. 第一性原理与核心剪裁结论

经过多轮代码库实证与对抗评审，本计划确立五条刚性工程准则：

1. **手稿技能 4 合 2（不建无 Agent 空壳插件）**：
   - 将 `manuscript-polishing` 并入 **`manuscript-writing`**（作者写作与润色视角），将 `peer-review-response` 并入 **`manuscript-review`**（审稿对抗与修回视角），保留两个核心旧 ID、淘汰 2 个高重叠子技能（`standaloneSkills`: `22 -> 20`）；
   - `paper-to-slides`、`humanizer`、`statistical-review`、`literature-review`、`grant-proposal`、`study-design`、`research-provenance` 全部保持独立原位，0 破坏 `stat_grim_pcheck` 与 `export-agent-skills.test.mjs`。
2. **UI 层级化走正交元数据，不撕裂中文分类**：保持现有标准中文 `metadata.category`（`"论文写作"` / `"文献与基金"` / `"科学分析"` / `"安全与合规"`），新增正交字段 `metadata.stage`（`"选题设计"` / `"文献证据"` / `"统计溯源"` / `"成稿发表"` / `"汇报传播"`）支持按科研阶段筛选；上下文折叠减负由 `dxsbiocc/phi` 主程序能力索引统一承担。
3. **零常驻工具 Schema 税（`scripts/` + `skill_run` 按需执行）**：新增的 3 个纯 Python 3 标准库只读体检脚本仅声明 `phi.environment: phi:python@1`，**不声明 `phi.scripts`、不占用 `toolPrefix`**，仅在对应技能激活时由模型通过核心工具 `skill_run` 按需触发。
4. **零重复轮子与单一真相源（SSOT）**：
   - 不重写联网引文核查（直接消费 `literature-library` 现有 `lit_verify_citations` 的 `citation_audit.json`）；
   - 不新建图表 QA 脚本、不动 `qa_single_plot.py`（直接流式增强现有 `audit_figure_qa.py`）；
   - 不新建根目录 `DATA_SOURCE_LICENSES.md`（统一维护在现有 `credentials/references/providers-and-licenses.md`）；
   - 不另建 `tests/evals/`（脚本真值进现有 `run_phi_bench.py`，元数据/死链/账实校验进 `tests/skills.test.mjs` 与 `tests/contracts.test.mjs`）；
   - 状态账本统一收敛至 `research_ledger.json`（由 `research-provenance` 定义 schema）。
5. **只读零损坏 + 抗恶意外部文件护栏**：砍掉高危 `.docx` OOXML 写回，所有办公/LaTeX 脚本均为只读校验；所有 ZIP/XML 解析强制防 Zip Bomb（单文件 `<= 32 MiB`、总解压 `<= 128 MiB`、条目 `<= 2000`）并拒绝 `<!DOCTYPE` / `<!ENTITY`；所有图像解析强制流式 `seek/read`（内存 `< 64 KB`，严格满足 B-03）。

---

## 2. 聚焦范围与变更清单

### A. 论文与发表工作流合并与增强（`resources/skills/`）

| 技能目录 | 升级与合并内容 | 确定性脚本（`skill_run` 按需调用，零常驻 Schema） |
| :--- | :--- | :--- |
| **`manuscript-writing`**（吸收 `manuscript-polishing`） | 统一承接**起草、结构重构、行级润色、字数压缩、中英学术翻译、LaTeX/Markdown 排版**（主 `SKILL.md` 区分 `draft` / `polish` 双模式，防止润色越界改论证）；迁入原 `manuscript-polishing/references/`（`latex-typography.md`、`zh-en-translation.md`）；新增 `references/overleaf-git-workflow.md`、`references/paper-types.md`；接入 `research_ledger.json` 术语表（`locked` vs `proposed`）与 Markdown Redline 输出；补 `metadata.stage: "成稿发表"` | `scripts/docx_inspect.py`（纯标准库只读 `.docx` 体检：提取标题/段落结构、检测断引用、标记 Word/Zotero/EndNote 域代码与 OMML 公式，防 Zip Bomb/XXE） |
| **`manuscript-review`**（吸收 `peer-review-response`） | 统一承接**投稿前模拟审稿、受邀期刊审稿人模式、选刊与拒稿风险评估、数据/代码可用性核查、审稿意见逐条修回与“承诺-正文一致性核查”**（主 `SKILL.md` 区分 `pre-submission` / `external-referee` / `rebuttal` 三模式）；新增 `references/external-referee-mode.md`、`references/journal-selection.md`、`references/rebuttal-playbook.md`（承接原 `peer-review-response` 核心协议 + 承诺-正文一致性核查）；增强 `references/data-code-availability.md`；消费 `lit_verify_citations` 的 `citation_audit.json`；补 `metadata.stage: "成稿发表"` | `scripts/check_compiled_refs.py`（纯标准库离线解析 `.tex` / `.bib` / `.aux` / `.log` 中的未定义引用、`[?]` 警告与孤立条目） |
| `manuscript-polishing` / `peer-review-response` | **归并删除**；同步清理并重定向全库 7 个外部技能（`study-design`、`statistical-review`、`grant-proposal`、`research-provenance`、`literature-review`、`paper-to-slides`、`humanizer`）的 Handoff 链接，并更新 `SOURCE.json` `counts.standaloneSkills`（`22 -> 20`） | — |
| `paper-to-slides` | 接入 5 类文章叙事弧与 `research_ledger.json` 关键数值核对；补 `metadata.stage: "汇报传播"` | `scripts/audit_pptx_quality.py`（纯标准库只读结构与预算 Linter：缺图、`[TBD]`/`[INSERT FIGURE]` 占位符、字号下限硬阻断；单页字数超预算仅报 `warning`；防 Zip Bomb/XXE） |
| `research-provenance` | 扩展 `references/ledger-and-contradiction-schema.md`：在 `research_ledger.json` 新增可选 `publishing: { paper_type, terminology: { locked, proposed } }` 与 `l1_exists` / `l2_metadata_match` / `l3_claim_alignment` 引文字段；补 `metadata.stage: "统计溯源"` | 保持现有 `prov_verify_lineage` / `prov_export_bundle` 不变 |
| `study-design` | 增补 Stage 0 苏格拉底式选题发散与研究问题收敛；补 `metadata.stage: "选题设计"` | 无新增脚本 |
| `skill-creator` | 增补 `references/workflow-distillation.md`（4 轮会话蒸馏成 Skill 协议，借鉴 GDM `workflow-skill-creator`） | 无新增脚本 |
| `credentials` | 在 `references/providers-and-licenses.md` 增量补齐文献与出版相关外部数据源条款（不新建独立根文档） | 无新增脚本 |
| `statistical-review` / `literature-review` / `grant-proposal` / `humanizer` | 补齐 `metadata.stage` 元数据，并更新指向已合并技能的 Handoff 链接；保持核心逻辑与 `stat_grim_pcheck` 100% 稳定 | 无新增脚本 |

### B. 科研图表配套增强（`resources/plugins/`）

- **`resources/plugins/visualization/`（轻量安全增强）**
  - 改造 `skills/omics-visualization/scripts/audit_figure_qa.py`：
    - 将现有 `path.read_bytes()` 重构为**流式 `seek/read`**（内存 `< 64 KB`，满足 B-03 大图安全）；
    - 纯标准库新增 **TIFF IFD 头检查**（识别 RGB vs RGBA、LZW 压缩标记与分辨率）；
    - 像素级灰度/色盲对比度与 PDF CropBox 检查作为**可选软依赖**（缺 Pillow/pypdf 时返回 `skipped`，绝不报错崩溃）。
  - 不修改 `qa_single_plot.py`。

### C. CI 与评测门禁增强（`tests/`）

1. **`tests/skills.test.mjs`**：
   - 新增全库 Handoff 零死链静态门禁（校验所有 `` -> `<skill-name>` `` 指向真实存在的技能，自动兜底本次 4 合 2 迁移零遗漏）；
   - 新增独立技能 `description` 长度预算与高频触发词重叠检测。
2. **`tests/contracts.test.mjs`**：
   - 新增 `SOURCE.json` `counts.{standaloneSkills,plugins,pluginSkills,connectors}` 与磁盘真实目录数强一致校验。
3. **`tests/benchmarks/phi_bench/run_phi_bench.py`**：
   - 将 3 个新只读脚本（`docx_inspect.py`、`check_compiled_refs.py`、`audit_pptx_quality.py`）与流式 TIFF `audit_figure_qa.py` 作为确定性 `skill_execution` 真值用例纳入基准测试。

---

## 3. 更新后的目录结构（精确变更视图）

```text
phi-packages/
├── SOURCE.json                                                  # [更新] standaloneSkills: 22 -> 20，记录版本与溯源
│
├── tests/
│   ├── skills.test.mjs                                          # [增强] Handoff 零死链 + 触发词重叠门禁
│   ├── contracts.test.mjs                                       # [增强] SOURCE.json counts 账实强一致校验
│   ├── test_stage4_fair_and_bench.py                            # [增强] 追加流式 TIFF 与新只读脚本单测
│   └── benchmarks/phi_bench/run_phi_bench.py                    # [增强] 追加 4 个只读/质检脚本真值用例
│
├── resources/skills/
│   ├── manuscript-writing/                                      # [合并增强] 吸收 manuscript-polishing
│   │   ├── SKILL.md                                             # [增强] 2.0.0 + stage: 成稿发表 + draft/polish 双模式 + phi:python@1
│   │   ├── references/
│   │   │   ├── journal-tiers.md                                 # [保留]
│   │   │   ├── reporting-guidelines.md                          # [保留]
│   │   │   ├── latex-typography.md                              # [迁入] 自 manuscript-polishing
│   │   │   ├── zh-en-translation.md                             # [迁入] 自 manuscript-polishing
│   │   │   ├── overleaf-git-workflow.md                         # [新增] Overleaf Git + 行内方括号指令
│   │   │   └── paper-types.md                                   # [新增] 5 类文章叙事弧
│   │   └── scripts/
│   │       └── docx_inspect.py                                  # [新增] 只读 .docx 体检（防 Zip Bomb/XXE，skill_run 调用）
│   │
│   ├── manuscript-review/                                       # [合并增强] 吸收 peer-review-response
│   │   ├── SKILL.md                                             # [增强] 2.0.0 + stage: 成稿发表 + 三模式 + phi:python@1
│   │   ├── references/
│   │   │   ├── citation-audit.md                                # [保留]
│   │   │   ├── sprint-contract-template.md                      # [保留]
│   │   │   ├── data-code-availability.md                        # [增强] 合入数据/代码分节规范与 Software Checklist
│   │   │   ├── external-referee-mode.md                         # [新增] 受邀期刊审稿人模式 + 四维检查清单
│   │   │   ├── journal-selection.md                             # [新增] 选刊与拒稿风险评估
│   │   │   └── rebuttal-playbook.md                             # [新增] 承接原 peer-review-response + 承诺-正文一致性核查
│   │   └── scripts/
│   │       └── check_compiled_refs.py                           # [新增] 离线 .tex/.bib/.aux/.log 检查（skill_run 调用）
│   │
│   ├── manuscript-polishing/                                    # [归并删除] 已并入 manuscript-writing
│   ├── peer-review-response/                                    # [归并删除] 已并入 manuscript-review
│   │
│   ├── paper-to-slides/
│   │   ├── SKILL.md                                             # [增强] 1.2.0 + stage: 汇报传播 + phi:python@1 + 更新 Handoff
│   │   └── scripts/
│   │       └── audit_pptx_quality.py                            # [新增] 只读结构阻断 + 字数 warning（skill_run 调用）
│   │
│   ├── research-provenance/
│   │   ├── SKILL.md                                             # [元数据] 补 metadata.stage: 统计溯源
│   │   └── references/
│   │       └── ledger-and-contradiction-schema.md               # [增强] SSOT 可选 publishing + L1/L2/L3 字段
│   │
│   ├── study-design/
│   │   └── SKILL.md                                             # [增强] 1.2.0 + stage: 选题设计 + Stage 0 选题发散
│   │
│   ├── skill-creator/
│   │   └── references/
│   │       └── workflow-distillation.md                         # [新增] 4 轮会话蒸馏协议
│   │
│   ├── credentials/
│   │   └── references/
│   │       └── providers-and-licenses.md                        # [增强] 增量补齐文献与出版数据源条款
│   │
│   ├── statistical-review/SKILL.md                              # [元数据+Handoff] 补 stage: 统计溯源；更新合并后引用
│   ├── literature-review/SKILL.md                               # [元数据+Handoff] 补 stage: 文献证据；更新合并后引用
│   ├── grant-proposal/SKILL.md                                  # [元数据+Handoff] 补 stage: 选题设计；更新合并后引用
│   └── humanizer/SKILL.md                                       # [元数据+Handoff] 补 stage: 成稿发表；更新合并后引用
│
└── resources/plugins/
    └── visualization/
        └── skills/omics-visualization/scripts/
            └── audit_figure_qa.py                               # [增强] 流式 seek/read + TIFF IFD + 软依赖灰度/PDF
```

---

## 4. 分阶段实施计划（3 个紧凑 Phase）

### Phase 1：治理门禁、SSOT 账本与元能力升级（P0）
1. 在 `tests/skills.test.mjs` 补齐 Handoff 零死链检测与触发词重叠检查；在 `tests/contracts.test.mjs` 补齐 `SOURCE.json` `counts` 账实一致校验。
2. 扩展 `research-provenance/references/ledger-and-contradiction-schema.md`（可选 `publishing` + `l1/l2/l3` 字段）。
3. 补齐科研相关技能的 `metadata.stage` 字段；升级 `study-design`（Stage 0）、`skill-creator`（`workflow-distillation.md`）与 `credentials/references/providers-and-licenses.md`。

### Phase 2：手稿 4 合 2 + 3 个只读 `skill_run` 脚本（P0）
1. 将 `manuscript-polishing` 归并至 `manuscript-writing`（2.0.0），将 `peer-review-response` 归并至 `manuscript-review`（2.0.0），删除两个旧目录，并同步更新 7 个外部技能的 Handoff 链接与 `SOURCE.json`（`standaloneSkills: 22 -> 20`）；升级 `paper-to-slides`。
2. 落地 3 个纯 Python 3 标准库只读脚本（`docx_inspect.py`、`check_compiled_refs.py`、`audit_pptx_quality.py`），统一内置 Zip Bomb / XXE 护栏、`encoding='utf-8'` 与 JSON stdout 输出。
3. 跑通 `tests/skills.test.mjs`、`tests/contracts.test.mjs`、`tests/plugin-portability.test.mjs` 与 `tests/export-agent-skills.test.mjs`。

### Phase 3：流式图表 QA 与 `phi-bench` 回归（P1）
1. 重构 `omics-visualization/scripts/audit_figure_qa.py` 为流式 `seek/read`，新增 TIFF IFD 头检查与软依赖灰度/PDF 检查。
2. 将 4 个只读/质检脚本真值用例接入 `tests/benchmarks/phi_bench/run_phi_bench.py` 与 `tests/test_stage4_fair_and_bench.py`，收口 `SOURCE.json`。

---

## 5. 验收门禁

```bash
node --test tests/contracts.test.mjs tests/skills.test.mjs tests/plugin-portability.test.mjs tests/content-boundaries.test.mjs tests/export-agent-skills.test.mjs tests/content-icons.test.mjs
python3 -m unittest tests/test_stage1_audit_skills.py tests/test_stage3_gates_and_graph.py tests/test_stage4_fair_and_bench.py
```

- 全部测试全绿，0 处 Handoff 死链，`SOURCE.json` 账实 100% 一致（`standaloneSkills: 20`）；
- 主 Agent 新增常驻工具 Schema 数为 **0**，新增 `toolPrefix` 数为 **0**；
- `docx_inspect.py`、`audit_pptx_quality.py` 通过 Zip Bomb / `<!ENTITY` 拒绝用例；`audit_figure_qa.py` 通过大 TIFF 流式低内存校验。
