# scRNA-seq Codex Skills

本分支提供 12 个可发现的 Skill，覆盖原有 18 个执行模块。旧编号保留给脚本、配置、结果和审计记录。新入口负责选择任务和审阅深度。所有模块仍可独立运行，使用相同的七组 Pixi 环境。

## 选择入口

| 新入口 | 任务与原模块编号 |
|---|---|
| [01-scrna-standardize-input](skills/01-scrna-standardize-input/SKILL.md) | `standardize` (01) |
| [02-scrna-quality-control](skills/02-scrna-quality-control/SKILL.md) | `calculate` (02)、`review` (03)、`filter` (04) |
| [03-scrna-preprocess-and-cluster](skills/03-scrna-preprocess-and-cluster/SKILL.md) | `benchmark` (05)、`cluster` (06) |
| [04-scrna-cell-annotation](skills/04-scrna-cell-annotation/SKILL.md) | `markers` (07)、`annotate` (08)、`subset` (09) |
| [05-scrna-score-programs](skills/05-scrna-score-programs/SKILL.md) | `score` (10) |
| [06-scrna-differential-expression](skills/06-scrna-differential-expression/SKILL.md) | `de` (11) |
| [07-scrna-pathway-enrichment](skills/07-scrna-pathway-enrichment/SKILL.md) | `enrich` (12) |
| [08-scrna-visualize-gene](skills/08-scrna-visualize-gene/SKILL.md) | `plot` (15) |
| [09-scrna-cell-composition](skills/09-scrna-cell-composition/SKILL.md) | `describe` (14)、`test` (13) |
| [10-scrna-discover-programs](skills/10-scrna-discover-programs/SKILL.md) | `discover` (16) |
| [11-scrna-infer-grn](skills/11-scrna-infer-grn/SKILL.md) | `infer` (17) |
| [12-scrna-prioritize-perturbation](skills/12-scrna-prioritize-perturbation/SKILL.md) | `prioritize` (18) |

仅解释结果时先读 RESULTS.md。已有实验设计、批准范围和参数可直接复用。按需读取模块 GUIDE.md，避免重复询问。按用户要求分步检查或批量执行，保留过滤、分辨率和正式注释的审阅条件。自建 QC 的人工双细胞评分与通用插件的 scDblFinder 属于不同方法，沿用项目已声明的调用方式，避免连续过滤。

### 本分支安装与调用

在已核对的源码目录执行以下命令。历史 tag v3.1.0 仍使用旧目录。

```bash
python3 scripts/install_skills.py --target ~/.codex/skills --force
python3 ~/.codex/skills/02-scrna-quality-control/scripts/run.py --stage review --config config/review.json
python3 ~/.codex/skills/04-scrna-cell-annotation/scripts/run.py --stage subset --config config/subset.json
```

默认先验证，执行时加 `--execute`。多任务入口需要 `--stage`，单任务入口可省略。01 保留原命令，不接收 stage 参数。QC 引导模式使用 `--stage guided` 与[计划模板](skills/02-scrna-quality-control/references/guided.example.json)，两份配置路径相对计划文件，配置内的路径按原执行器规则解析。两步使用同一个 Seurat 对象和样本字段，审阅配置的 `input.qc_metadata` 指向计算阶段的 metadata.tsv.gz。引导模式完成后停在审阅，仅 `filter` 使用已批准的过滤决策表。建议对新审批填写 `approval.decision_sha256`，内容改变时拒绝执行。旧配置仍可用。

安装器备份原目录，并在旧模块名下以相对链接保留 scripts 和 references。17 个兼容目录不含 SKILL.md，不增加可发现的入口。安装目录要支持符号链接。单独分发的 .skill 包只需新入口及内部模块。仅正式安装时创建旧命令路径，手动解压可直接使用包内 modules/<原模块名>/scripts。源码的原 02–18 目录位于 modules，01 保留在 skills。输出文件不会因入口重命名而迁移。

[输出保护基线](release/output-baseline.json)记录改造前的脚本指纹和最低交付清单。[合成测试快照](release/fixture-deliverables.json)记录旧版实际交付文件、表头、行数及可识别的 PDF 页数。覆盖范围限于该测试数据与选定参数。

独立轨迹分析入口保存在 [standalone/scrna-trajectory](standalone/scrna-trajectory/SKILL.md)，使用 `python3 scripts/package_skills.py --trajectory` 一起打包。它沿用单独的运行环境，不改变 12 个标准入口的安装方式。

## 新分析的看图方式

每个队列单独保存。新配置把计算目录设为 `results/<队列>/<阶段>/_data`，下游输入和审批记录沿用该目录里的实际路径。运行成功后，直接打开阶段目录里的编号 PDF 和 `RESULTS.md`。完整原图、计算表格、对象、日志及追溯记录留在 `_data`。同类图按比较合订，使用 PDF 书签定位原图。缺少 Ghostscript 或无法合订时会分别提供原图。只有数据的步骤提供摘要。

沿用旧配置时保留原路径。已经审阅的结果无需移动。一个阶段有多个独立配置时，按对应 SKILL.md 中的 `--runs` 说明合订同一队列的结果。不得自行减少交付项，用途不确定时先询问。

优先打开 `00_Matrix.pdf`。聚类阶段展示每个簇的样本贡献，差异阶段展示逐样本表达和效应，富集阶段按方法汇总。默认展示校正 P 值排名前 30 项和任一比较校正 P 值不超过 0.05 的全部条目。星号标记显示阈值，不改变分析阈值。完整检验结果仍在原表中。矩阵使用 Rscript，多页合并使用 Ghostscript。

火山图、MA 图、重复的 Top DE 热图、分库气泡图和 NES 单图默认关闭。仅在明确要求复现老版图形时使用 `plots.legacy_panels=true`，单基因火山高亮由 `plots.volcano_highlight` 单独控制。历史结果不清理。

## 原执行模块参考

下文沿用原执行编号，便于查找已有配置、运行记录及脚本。

## 结果目录约定

阶段目录直接展示主要图片、完整科学结果表和人工审核表。运行清单、session 信息、工作流状态与日志统一写入阶段内的 `_provenance/`；共享 runner 的默认 dry-run 清单写入配置目录内的 `_provenance/`。显式指定的 `--manifest`、tmux 日志和状态路径仍予以尊重。

这项调整不删除历史记录，不改变计算、对象位置或图片格式。旧结果仍按旧路径查找；后续自定义作图也遵循相同收纳规则。设计审计、失败任务、基因覆盖和审核决策等影响解释的信息不能因“精简”而隐藏。对象迁移需单独核查下游引用。详见共享的[输出布局说明](toolkit/references/output-layout.md)。

06/07/08/11/12 已接入固定 `paper_v1` 绘图：默认 PDF，PNG 为显式选择的 300 dpi 替代格式；按标签固定颜色、UMAP/dotplot/FeaturePlot 分页，以及差异与富集的论文式摘要图。其他图族仍保留原有绘图实现，详见[图谱及分批状态](toolkit/references/figure-catalog.md)。

## 一、工作流总览

主流程如下：

```text
01 输入标准化
  ↓
02 计算 QC 指标
  ↓
03 生成 QC 审阅图表（不筛选）
  ↓ 人工确定并批准逐细胞决策
04 应用已批准的 QC 过滤
  ↓
05 整合/批次校正基准评估（按需运行）
  ↓
06 预处理与聚类
  ↓
07 查找 cluster marker
  ↓
08 准备注释审阅 → 人工确认 → 写入正式注释
  ↓
09 导出目标细胞子集（按需运行）
  ├─→ 10 基因集/通路程序评分
  ├─→ 11 样本级差异表达
          ↓
        12 ORA/GSEA 通路富集
  ├─→ 13 细胞类型组成与局部邻域丰度变化
  ├─→ 14 细胞组成、比例与批次诊断可视化
  ├─→ 15 目标基因表达与既有差异结果可视化
  ├─→ 16 cNMF 程序发现 → 人工选 k → consensus 与程序解释
  ├─→ 17 GRN 推断 → regulon → 单细胞 AUCell
  └─→ 18 Augur 细胞类型响应优先级（探索性细胞级 CV）
```

几个重要边界：

- `03` 只生成 QC 审阅材料，不删除细胞。
- `04` 只执行已经人工批准的逐细胞决策，不自行发明阈值。
- `05` 是方法比较步骤，不是每个项目都必须做；未校正的 `none` 始终作为基线。
- `07` 的 FindAllMarkers 用于注释证据，不能代替样本级疾病差异分析。
- `08` 必须先生成审阅表，再使用人工确认的完整决策表写入标签。
- `09` 只负责导出子集，不隐式完成子集 QC、整合、重聚类或注释。
- `11` 正式推断默认使用样本级 pseudobulk DESeq2，细胞不是生物学重复。
- `12` 读取完整差异结果表进行富集；也支持对既有富集表单独重绘数据库图册、证据/核心基因矩阵及可选 GO 语义模块，不重复计算富集。
- `13` 比较的是样本间相对组成或 Milo 邻域丰度，必须先声明分母；它不等于绝对组织细胞数量。
- `14` 用于 cluster、注释、状态或任意分类元数据的样本级组成展示和批次诊断；它不执行正式丰度推断，也不把 cluster 自动转换为注释。

## 二、历史版本安装参考（v3.1.0）

推荐从固定 release tag 安装，确保不同机器使用同一套代码：

```bash
git clone --branch v3.1.0 --depth 1 git@github.com:Az-Fan/scrna-codex-skills.git
python3 scrna-codex-skills/scripts/install_skills.py --target ~/.codex/skills
```

更新已有安装：

```bash
git -C scrna-codex-skills fetch --tags
git -C scrna-codex-skills checkout v3.1.0
python3 scrna-codex-skills/scripts/install_skills.py --target ~/.codex/skills --force
```

安装到 Claude Code 时，把目标改为 `~/.claude/skills`。安装后重新启动 agent 会话，使 skill discovery 读取新版本。安装脚本只组装 skill 自身的指令和执行器，不修改项目数据与 pixi 环境。

开发分支安装器会先构建完整的 12 个入口及 18 个模块，再替换安装目录。旧文件和遗留的 `03.1-scrna-apply-qc-filter` 会迁入安装目录之外的备份目录；构建或替换失败时保留或恢复旧安装。安装器不修改其他 skill。若曾直接改动安装文件，先把有效改动迁回规范源码。

## 三、通用使用方式

### 1. 在项目中保存配置

每个执行模块都提供 `references/config.example.json`。建议将适配后的配置保存在分析项目的 `config/` 目录，并让 `output_dir` 指向新的阶段目录。不要直接修改 skill 内的示例文件。

### 2. 先做 dry-run

以下命令只校验配置并生成执行 manifest，不执行完整分析：

```bash
python3 ~/.codex/skills/<module-name>/scripts/run.py --config config/example.json
```

检查 manifest 中的输入对象、元数据字段、pixi 环境、参数、输出目录和实际命令，确认无误后再执行：

```bash
python3 ~/.codex/skills/<module-name>/scripts/run.py \
  --config config/example.json \
  --execute
```

### 3. 长任务使用 tmux supervisor

`02`、`04`–`13`、`16` 带有统一的 tmux 监督器。dry-run 仍在前台执行；只有已经确认的 `--execute` 命令才放入 tmux：

```bash
python3 ~/.codex/skills/<module-name>/scripts/run_in_tmux.py \
  --session unique-session-name \
  --cwd /absolute/path/to/project \
  --log results/<stage>/_provenance/tmux.log \
  --status results/<stage>/_provenance/tmux_status.json \
  --execute \
  -- python3 ~/.codex/skills/<module-name>/scripts/run.py \
     --config /absolute/path/to/config.json \
     --execute
```

监督器拒绝重复的活动 session，并记录独立的日志和状态 JSON。科学完成状态仍以 skill 自己的 `_provenance/run_manifest.json`、状态表和必要结果文件为准。

### 4. 注册环境

| Skill | 默认复用的 pixi 项目 |
|---|---|
| `01`–`04` | `01-scrna-qc` |
| `05`–`06` | `03-integration` |
| `07`–`09` | `02-annotation` |
| `10` | `05-pathway_program` |
| `11`–`12` | `06-deg-analysis` |
| `13` | `07-cell-abundance`（R 方法为 `default`，scCODA 为 `sccoda`） |
| `14`–`15` | `02-annotation` |
| `16` | `05-pathway_program`（Seurat 导出用 `default`，cNMF 用 `cnmf`） |
| `18` | `07-cell-abundance`（Seurat 导出用 `default`，Augur 用现有 `sccoda` Python 中的 pertpy） |

完整兼容性说明见 [toolkit/references/compatibility.md](toolkit/references/compatibility.md)。

每个 skill 均可运行 `scripts/check_dependencies.py --config <项目配置>`，按输入/输出格式与所选方法检查真实依赖。只运行 `--help` 或不提供配置的基础探测不能证明所有可选分支可用。整合评价会检查配置中的 Python 和 `scib_metrics`；QS 输入和显式 QS 输出会要求 `qs`。

七组环境的配置和锁文件随仓库维护在 [environments](environments/README.md)，安装 skill 不会自动安装这些环境。环境根目录按 `runtime.pixi_root`、`SCRNA_PIXI_ROOT`、`~/projects/scrna_envs` 的优先级选择；02、03 使用配置里的 `pixi.project` 和 `pixi.environment`。05 默认使用整合项目的 `scvi` Python，13 的 scCODA 使用丰度项目的 `sccoda` Python，17 使用 GRN 项目的 `pyscenic` Python；明确指定的解释器覆盖优先，路径错误会失败。

核查当前环境配置、解释器和补装包：

```bash
python3 scripts/manage_environments.py --target ~/projects/scrna_envs
```

新机器显式部署配置并安装锁定的依赖：

```bash
python3 scripts/manage_environments.py --target ~/projects/scrna_envs --apply --install
```

更新已有环境配置时加 `--force`，旧配置会先备份；加 `--install` 才安装依赖。分析阶段直接使用已安装的 R/Python，02、03 的 Pixi 命令使用 `--frozen --no-install`，不会重新求解、安装或升级环境。运行记录包含环境配置和锁文件的 SHA256。补装 R 包由 `supplemental-r.json` 固定版本、源归档校验值和适用的 Git 提交；分析任务不会调用补装程序。

## 四、执行模块的输入、用法和输出

### 01-scrna-standardize-input：标准化输入和元数据

**什么时候用**

用于一个数据集首次进入分析流程，或把已有 10x/Seurat 数据迁移到稳定的下游对象契约。它负责确认矩阵方向、基因标识、条形码、样本字段和来源，不应改变原始生物学数值。

**主要输入**

- `input.path`：10x 矩阵目录、10x H5，或 Seurat `.rds/.qs` 对象。
- `input.format`：通常使用 `auto`，也可明确指定格式。
- `metadata.sample`：对象中的样本字段。
- `project.id`、`output_dir`。
- 可选 `output.object_format=auto|qs|rds`。

配置模板：[config.example.json](skills/01-scrna-standardize-input/references/config.example.json)。

**运行**

```bash
python3 ~/.codex/skills/01-scrna-standardize-input/scripts/run.py \
  --config config/01_standardize_input.json
python3 ~/.codex/skills/01-scrna-standardize-input/scripts/run.py \
  --config config/01_standardize_input.json --execute
```

**主要输出**

- `standardized_object.qs` 或 `standardized_object.rds`：标准化 Seurat 对象。
- `cell_metadata.tsv`：完整细胞元数据。
- `samples.tsv`：每个生物学样本一行的样本表。
- `field_mapping.json`：源字段到 sample/condition/batch 等角色的映射。
- `provenance.json`：来源、格式、维度和变换记录。
- `_provenance/run_manifest.json`：本次运行配置与文件清单。

详细对象约定见 [input-contract.md](skills/01-scrna-standardize-input/references/input-contract.md)。原始输入不会被覆盖。

### 02-scrna-calculate-qc-metrics：计算逐细胞 QC 指标

**什么时候用**

用于过滤前计算可用 QC 指标。支持 STARsolo 目录和含 raw counts 的 Seurat 对象；缺少 GTF、Velocyto 或可选软件包时，相关指标会被明确记录为 skipped，而不是静默消失。

**主要输入**

- 现有 pixi 可执行文件、pixi 项目和 environment。
- `input.type=seurat|starsolo`。
- Seurat 模式：`input.object`；STARsolo 模式：`input.starsolo_dir` 和样本声明。
- `metadata.sample`，可选 `metadata.batch`。
- `parameters.species=mouse|human`、raw-count assay、线粒体基因模式和随机种子。
- 可选 GTF、Velocyto、DecontX 设置和并行样本数。
- 明确的 `output_dir`。

配置模板：[config.example.json](modules/02-scrna-calculate-qc-metrics/references/config.example.json)。

**主要输出**

Seurat 输入时：

- 可选（output.save_object=true）`qc_metrics_object.rds`：添加 QC metadata 的派生对象。
- `metadata.tsv.gz` 为默认逐细胞 QC 表。03 和 04 使用相同的原对象与 `input.qc_metadata` 读取此表，按条码对齐。
- `qc_diagnosis.pdf`：基础 QC 诊断图。
- `_provenance/`：供执行器审计的指标状态、运行清单和日志；不作为主要结果展示。

STARsolo 输入时，每个样本目录只保留 `counts.mtx.gz`、`features.tsv.gz`、`metadata.tsv.gz` 和 `qc_diagnosis.pdf`；所有样本的指标状态合并到输出根目录的 `_provenance/metric_status.tsv`。

可能计算的字段包括 `n_genes`、`n_UMIs`、`mito_frac`、`chrY_frac`、`nuclear_frac`、`ambient_frac_decontx`、`doublet_score`、细胞周期和血红蛋白评分。具体定义见 [input-output.md](modules/02-scrna-calculate-qc-metrics/references/input-output.md)。本 skill 不过滤细胞。

### 03-scrna-review-qc：生成 QC 审阅图表

**什么时候用**

用于过滤前后审阅 QC 分布、样本差异和候选阈值。它自动识别现有 QC 字段，并可结合 condition、batch、cluster、annotation 和 UMAP；缺失的可选字段会跳过。

**主要输入**

- 含 QC metadata 的 Seurat `.rds/.qs`。
- 现有 pixi 项目和 environment。
- 必需 `metadata.sample`；condition、batch、cluster、annotation 可选。
- `output.detail_level=compact|full`。
- 可选候选阈值 `thresholds`，但这些阈值仍需人工审阅。

配置模板：[config.example.json](modules/03-scrna-review-qc/references/config.example.json)。

**主要输出**

compact 模式根目录提供：

- `qc_atlas.pdf`：紧凑的样本、聚类和共享坐标 UMAP 总览，默认仅 PDF；`output.figure_format=png` 可改用 300-dpi PNG，替代 PDF；每页最多 8 个样本或 24 个聚类，超出时分页。
- `qc_supplement.pdf`：保留原有注释、次要指标、候选保留率及全部可用指标的 UMAP 诊断。
- `threshold_review.tsv`：候选阈值及待审批字段。
- `qc_summary_by_sample.tsv`：样本级 QC 汇总。
- `sample_display_summary.tsv`、可用时的 `qc_summary_by_cluster.tsv` 和 `cluster_sample_composition.tsv`：显示单位的样本中位数、源单位的聚类中位数和聚类内样本组成。
- `_provenance/run_manifest.json`。

`display` 支持样本标签、颜色、线粒体源单位、焦点聚类和 UMAP reduction。`approved_rules` 只展示已有批准决策的参考线，须填写 `approved_rules_source`。`output.detail_level=full` 时，额外的指标可用性、分位数、候选保留率、绘图状态表放在 `details/`；独立诊断 PNG 还需显式启用 `output.preview_png=true`。此步骤不会生成过滤对象，也不会自动填写批准状态。

### 04-scrna-apply-qc-filter：应用已批准的 QC 决策

**什么时候用**

仅在逐细胞过滤决策已经完成科学审阅并明确批准后使用。这个 skill 负责可靠执行和审计，不负责推导阈值。

**主要输入**

- `input.object`：含 raw counts 的 Seurat `.rds/.qs`。
- `input.decision_table`：覆盖对象全部细胞且每个 cell ID 唯一的 TSV/TSV.GZ。
- `decision.cell_id_column`。
- `decision.include_all_true`：必须全部为真的列。
- 可选 `decision.exclude_any_true`：任一为真即排除的列。
- `decision.expected_retained_cells`：人工批准的预期保留细胞数。
- `metadata.sample`，可选 `metadata.condition`。
- `approval.status=approved`、批准时间和说明。
- 新的 `output_dir` 与输出对象名。

配置模板：[config.example.json](modules/04-scrna-apply-qc-filter/references/config.example.json)，严格契约见 [filter-contract.md](modules/04-scrna-apply-qc-filter/references/filter-contract.md)。

**主要输出**

- `filtered_object.qs/.rds`：只含 raw counts 和保留 metadata 的交接对象，不继承 reductions/graphs。默认 `output.object_format=auto`，没有 `qs` 时写 RDS；显式指定的扩展名始终受尊重。
- `cell_filter_decisions.tsv.gz`：完整逐细胞输入决策、最终 retained 和原因。
- `filter_summary_by_sample.tsv`。
- 可选 `filter_summary_by_condition.tsv`。
- `filter_decision_counts.tsv`：各排除/保留原因计数。
- `approved_filter_record.tsv`：批准内容、预期细胞数和决策表 SHA-256。
- `_provenance/session_info.txt`、`_provenance/run_manifest.json`。

对象保存采用临时文件、回读验证和原子最终化；实际保留数与批准数不一致时立即停止。

### 05-scrna-benchmark-integration：比较批次校正方案

**什么时候用**

当项目需要判断是否校正批次、选择方法或评估过度校正时使用。支持 `none`、Harmony、Seurat RPCA、scVI、scANVI、BBKNN 和外部预计算 embedding。不是所有项目都需要运行。

**主要输入**

- 过滤后的 Seurat 对象和 assay。
- `metadata.sample`。
- 一个或多个明确的 `metadata.batch_variables`。
- condition 和可信 biological labels，用于混杂与生物学保真审计。
- 用户明确选择的方法及参数网格、dims、邻居数、随机种子。
- 明确选择的 batch-removal 与 biological-conservation 指标。
- 只生成用户请求的图；marker/program 图还需要用户提供基因集。

配置模板：[config.example.json](modules/05-scrna-benchmark-integration/references/config.example.json)。方法和指标语义见 [benchmark-criteria.md](modules/05-scrna-benchmark-integration/references/benchmark-criteria.md)。

**主要输出**

- `method_runs.tsv`/`method_runs_r.tsv`：各场景运行状态。
- `metric_results_long.tsv`：逐场景、batch、label、metric 的长表。
- `method_summary.tsv`、`method_ranking.tsv`、`skipped_metrics.tsv`。
- `design_confounding.tsv`：batch-condition 列联表和混杂指标。
- 用户选择的 UMAP、score heatmap、tradeoff、marker/program retention 图。
- 可选（output.save_object=true）`integration_benchmark_object.qs` 或 embedding bundle。
- `recommendation.md` 与 `recommendation_status.json`。
- `_provenance/run_manifest.json`。

当 batch 与 condition 完全混杂，或请求的排名指标均不可用时，推荐状态必须为 `unresolved`。不会仅凭 UMAP “混得好”自动选方法。

### 06-scrna-preprocess-and-cluster：预处理和聚类

**什么时候用**

用于 QC 过滤之后的 Normalize/HVG/Scale/PCA、可选回归、可选 Harmony、邻居图、UMAP 和聚类。默认先诊断并推荐流程。用户可以指定方案，也可以授权技能选择对照。

**主要输入**

- 含 raw counts 的 Seurat `.qs/.rds`。
- `input.assay`、`metadata.sample`、condition/batch 字段。
- `input.qc_status=filtered|unfiltered`；未过滤对象还必须设置 `input.allow_unfiltered=true`，且结果标记为探索性。
- 明确选择标准、细胞周期回归、Harmony、回归后 Harmony，或多方案比较。
- normalization、HVG、PCA dims、邻居参数、UMAP 参数和随机种子。
- fixed resolution，或 guided resolution scan。

固定分辨率配置见 [config.example.json](modules/06-scrna-preprocess-and-cluster/references/config.example.json)；guided 扫描见 [config.guided.example.json](modules/06-scrna-preprocess-and-cluster/references/config.guided.example.json)；确认分辨率后使用 [config.finalize.example.json](modules/06-scrna-preprocess-and-cluster/references/config.finalize.example.json)。

**交互方式**

- 先检查输入、样本设计和已有结果，再按[判断指南](modules/06-scrna-preprocess-and-cluster/references/decision-guide.md)推荐流程并说明证据。
- 执行模式支持 `1 = Guided`、`2 = Batch`；输入编号即可，不要求重复表述。
- Guided 会先检查对象，再把 normalization/HVG、细胞周期与校正、PCA、邻居图、resolution 扫描、UMAP 和随机种子汇总成一张参数清单。
- 用户对整张清单确认一次后，连续完成配置生成、依赖检查、dry-run 和扫描执行；用户要求逐项审阅时按阶段暂停，也不会在输入检查后重复询问已经确认的参数。
- 只有对象检查发现参数不兼容或需要改变已选 workflow 时，才针对受影响项目追加一次确认。
- 扫描完成后仍需单独确认最终 resolution；这是科学决策门，而不是运行参数的重复确认。

**主要输出**

每次运行：

- `preprocessed_clustered_object.qs`。
- `scenario_summary.tsv`、`scenario_cluster_similarity.tsv`。
- `<scenario>_elbow.pdf`。
- `_provenance/workflow_state.json`、`_provenance/session_info.txt`、追加式 `_provenance/run.log`。
- `_provenance/run_manifest_preprocess.json`；finalize 时另写 `_provenance/run_manifest_finalize.json`。

固定或人工确认聚类还输出：

- `cell_assignments.tsv`。
- `<scenario>_cluster_sizes.tsv`。
- `<scenario>_sample_cluster_counts.tsv`。
- `<scenario>_umap_diagnostics.pdf`（超过四个分组面板时分页）。

resolution scan 还输出：

- `<scenario>_umap_clusters_by_resolution.pdf`。
- `<scenario>_clustree_resolution.pdf`。
- `<scenario>_resolution_stability.tsv/.pdf`。

guided 模式只给出稳定性推荐并暂停，必须由用户确认 resolution 后再 finalize；推荐值不等于生物学最优值。完整契约见 [input-output.md](modules/06-scrna-preprocess-and-cluster/references/input-output.md)。

### 07-scrna-find-cluster-markers：查找 cluster marker

**什么时候用**

在聚类完成后、正式注释前运行。它用 FindAllMarkers 比较 cluster，生成无偏 marker 证据；不用于 PAH vs control 等条件差异推断。

**主要输入**

- 已聚类的 Seurat 对象。
- `metadata.cluster` 或活动 identities。
- normalized RNA/SCT assay；缺少 data layer 时可配置在内存中 LogNormalize。
- `test_use`、`only_pos`、`logfc_threshold`、`min_pct`、`min_diff_pct`、`return_thresh`。
- `reporting.top_n` 和 dotplot 每簇基因数。

配置模板：[config.example.json](modules/07-scrna-find-cluster-markers/references/config.example.json)。

**主要输出**

- `cluster_markers.tsv`：Seurat 返回的完整 marker 表，加每簇 rank。
- `top_cluster_markers.tsv`：确定性排序后的展示用 top marker。
- `cluster_marker_summary.tsv`：每簇细胞数和 marker 数，包括零 marker 的簇。
- `top_marker_dotplot.pdf`。
- `_provenance/run_manifest.json`。

解读时应检查 sample-specific cluster、微小簇、线粒体/核糖体/应激/细胞周期/环境 RNA 等信号，见 [marker-interpretation.md](modules/07-scrna-find-cluster-markers/references/marker-interpretation.md)。

### 08-scrna-annotate-cells：人工审阅并应用细胞注释

这个 skill 有两个必须分开的 action。

#### A. `prepare_review`

**输入**

- 已聚类对象、sample/condition、确认的 cluster 字段和 UMAP reduction。
- 优先提供 `07` 的完整 marker 表 `input.markers`。
- 可选 canonical marker 分组，用于 dot plot。
- 只有需要兼容旧流程时才设置 `clustering.compute_if_missing=true`。

**输出**

- `cluster_markers.tsv`：复用或显式回退计算的完整 marker 表。
- 新项目统一使用 `08-annotation/review/` 保存审阅材料，正式结果放在 `08-annotation/`。授权清理时使用 `review_object.R` 校验和恢复中间对象。
- `annotation_review.tsv`：待人工填写的候选 broad/fine/state、证据、冲突、sample bias、QC flag、confidence 和 decision。
- `clustered_object.qs`。
- `cluster_umap.pdf`、`cluster_sample_umap.pdf`。
- 可选 `canonical_marker_dotplot.pdf`。
- `_provenance/run_manifest.json`。

配置模板：[config.example.json](modules/08-scrna-annotate-cells/references/config.example.json)。

#### B. `apply_confirmed`

**输入**

- 同一个聚类对象和 cluster/reduction 字段。
- 必须使用 prepare 生成的 `clustered_object.qs` 和 `_provenance/annotation_review_record.json`，绑定最终人工批准的 TSV、review record SHA256 和 review run ID。原始输入可能在 prepare 时被标准化或聚类，不能代替绑定的派生对象。
- 完整人工决策 TSV；每个对象 cluster 必须恰好出现一次。
- broad、fine、可选 state 列，以及 `decision=confirmed`。

**输出**

- `annotated_object.qs`：写入 broad/fine/可选 state 的派生对象。
- `cell_annotations.tsv`：完整逐细胞标签。
- `annotation_summary.tsv`：每簇决定与细胞数。
- `annotated_umap.pdf`。
- `cluster_sample_condition_umap.pdf`。
- `_provenance/session_info.txt`、`_provenance/run_manifest.json`。

应用配置见 [config.apply.example.json](modules/08-scrna-annotate-cells/references/config.apply.example.json)，决策表要求见 [annotation-review.md](modules/08-scrna-annotate-cells/references/annotation-review.md)。部分、重复、空白或未确认的决策表会被拒绝；注释过程不删除细胞，也不覆盖 cluster ID。

批准后修改表、审查记录或对象会被拒绝。审批绑定防止内容漂移，`source=human` 字段本身不证明人工授权；agent 必须依据用户对最终版本的实际明确确认。旧的无绑定审查需要重新 prepare。

### 09-scrna-export-subset：导出目标细胞子集

**什么时候用**

从已注释对象中选择一个或多个正式标签，生成一个可交给下游 QC、重聚类、评分或 DE 的派生对象。例如导出 vascular EC，但不在此步骤完成 EC 重分析。

**主要输入**

- `input.object`：通常为 `08` 的 annotated object。
- `metadata.sample`。
- `metadata.cell_type`：用于筛选的正式注释列。
- `subset.include`：精确 inclusion labels。
- 新的 `output_dir`。

配置模板：[config.example.json](modules/09-scrna-export-subset/references/config.example.json)。

**主要输出**

- 可选（output.export=object 或 both）`subset_object.qs`。
- 可选（output.export=matrix 或 both）`subset_counts.mtx`：raw-count 稀疏矩阵。
- `subset_metadata.tsv`。
- `subset_summary.tsv`：按样本等维度的保留汇总。
- `barcodes.tsv`，矩阵导出时另存 `features.tsv`。
- `_provenance/run_manifest.json`。

父对象不会被修改。导出后的 QC、整合、聚类、marker 和注释必须使用相应 skill 单独完成。

### 10-scrna-score-programs：基因集和通路程序评分

**什么时候用**

用于 Hallmark、代谢、信号通路和自定义 signature 的逐细胞评分。支持 VISION、AUCell、UCell、AddModuleScore 和 PROGENy；支持 inline、GMT、MSigDB 和 scMetabolism 资源。

**主要输入**

- Seurat 对象、assay、layer 和 species。
- 一个或多个显式 `tasks`；每个 task 指定 name、method、gene-set source 和 coverage policy。
- 可选 `summarize_by`，建议至少包含 sample，并按需要加入 cell type/condition。
- 随机种子、cores、资源缓存目录和输出格式。

配置模板：[config.example.json](modules/10-scrna-score-programs/references/config.example.json)。方法选择和 layer 要求见 [scoring-methods.md](modules/10-scrna-score-programs/references/scoring-methods.md)。

**主要输出**

- 可选（output.save_object=true）`program_scored_object.qs/.rds`：每个任务作为 namespaced assay 附加到派生对象。
- `scores/<task>_scores.tsv.gz`：完整 cell × program 分数矩阵。
- `scores/<task>_<cache-key>.rds`：可复现缓存。
- `signature_coverage.tsv`：输入、匹配、缺失基因和 coverage status。
- `assay_feature_mapping.tsv`：导出 signature 名和 Seurat assay feature 名映射。
- `score_summary.tsv`：按配置字段汇总的描述性结果。
- `figures/<task>_group_mean_heatmap.pdf`。
- `_provenance/task_manifest.json`、`_provenance/session_info.txt`、`_provenance/run_manifest.json`。

不同方法的绝对分数不能直接比较。按 condition 的正式推断仍必须以独立样本为统计单位，见 [interpretation-and-inference.md](modules/10-scrna-score-programs/references/interpretation-and-inference.md)。

### 11-scrna-run-differential-analysis：差异表达分析

**什么时候用**

用于全对象、细胞类型、亚型或 cluster 的条件比较。正式推断默认使用 raw counts 按 `sample × population` 聚合的 pseudobulk DESeq2。Seurat Wilcoxon/MAST/LR 只作为明确标注的细胞级探索性分析。

**主要输入**

- 含 raw counts 的 Seurat `.rds/.qs`。
- `metadata.sample`、`metadata.condition`，可选 `metadata.population` 和 covariates。
- `population.mode=all|selected`、include/exclude labels。
- 一个或多个 comparison：`id`、`numerator`、`denominator`。
- `analysis.method=pseudobulk_deseq2`、assay、设计公式和样本/细胞/基因过滤下限。正式 DE 还需声明 `analysis.counts_source.kind=raw_umi` 或 `raw_read`；可提供原始对象做逐项 counts 核对。
- `padj_threshold`、`lfc_threshold`。
- 默认 `lfc_shrink=true`，要求 apeglm 成功；正 log2FC 始终表示 numerator 高于 denominator。

配置模板：[config.example.json](modules/11-scrna-run-differential-analysis/references/config.example.json)，设计规则见 [statistical-design.md](modules/11-scrna-run-differential-analysis/references/statistical-design.md)。

正式 DE 当前仅支持带截距的显式加性设计。交互、变换和无截距公式会被拒绝；数字参数由 Python 与 R 双层校验，具体范围与支持语法见上述设计规则。

**主要输出**

根目录：

- `design_audit.tsv`：重复、设计和混杂审计。
- `task_status.tsv`：每个 population × comparison 的状态。
- `all_comparisons.tsv`：所有任务的完整基因结果。
- `significant_all_comparisons.tsv`：展示/交接用显著结果子表。
- `DEG_count_summary.pdf`。
- `_provenance/session_info.txt`、`_provenance/run_manifest.json`。

每个 `comparisons/<population>__<comparison>/`：

- `sample_cell_counts.tsv`、`sample_design.tsv`。
- `effect_size_audit.tsv`：apeglm 是否请求、应用和回退原因。
- `pseudobulk_data.rds`。
- `all_genes.tsv`：保留所有返回基因和 tested/filter_reason。
- `significant_genes.tsv`、`upregulated_genes.tsv`、`downregulated_genes.tsv`。
- 样本诊断图 `pseudobulk_PCA.pdf` 和阶段综合矩阵 `00_Matrix.pdf`。
- 任务失败时保留 `ERROR.txt`，其他成功任务不被丢弃。

apeglm 只替换 log2FC 和 lfcSE；p 值、padj 和 Wald stat 仍来自未收缩 DESeq2 Wald 检验。完整字段与状态契约见 [input-output-contract.md](modules/11-scrna-run-differential-analysis/references/input-output-contract.md)。

### 12-scrna-run-pathway-enrichment：独立 ORA/GSEA 富集

**什么时候用**

用于读取 `11` 的完整差异结果，或外部 CSV/TSV/TXT/XLS/XLSX 差异表，运行 GO-BP/MF/CC、KEGG、Reactome 和 Hallmark ORA/GSEA。它不会重新计算 DE。

**主要输入**

- 一个 `input.differential_table`，或多个 `input.differential_tables`。
- `analysis.stage=enrichment_only`。
- species 和 `gene_id_type`。
- 明确的列映射：gene、log2FC、pvalue、padj、stat、population、comparison。
- ORA 的 padj/LFC 阈值与最小输入基因数。背景默认采用 `multiple_testing_eligible`；完整状态与背景审计规则见 skill 11 的输入输出契约及共享 enrichment-design。
- GSEA gene-set size 范围。
- 请求的数据库，以及绘图 top-N、标签换行宽度和每页 term 数。

配置模板：[config.example.json](modules/12-scrna-run-pathway-enrichment/references/config.example.json)。

**主要输出**

根目录：

- `task_status.tsv`。
- `enrichment_all_comparisons.tsv`：所有成功任务的完整合并结果。
- `_provenance/session_info.txt`、`_provenance/run_manifest.json`。

每个 `comparisons/<task>/`：

- `standardized_input_table.tsv` 和 `input_column_mapping.tsv`：外部输入标准化与列映射审计。
- `enrichment/`：富集结果目录，其中包含：
  - `gene_id_mapping.tsv`：成功映射的输入 ID；可与标准化完整输入表核对未映射 ID。
  - `enrichment_status.tsv`：逐数据库 completed/empty/skipped/failed。
  - 每个数据库、方法和方向的完整 `*_full.tsv`。
  - 阶段级 `00_Matrix.pdf` 汇总 GSEA 和 ORA，按方法分别分页。

单个数据库失败不会删除其他数据库的成功结果。矩阵每页最多 46 行、12 列。设计说明见 [enrichment-design.md](toolkit/references/enrichment-design.md)。

### 13-scrna-test-cell-abundance：细胞组成和局部丰度变化

**什么时候用**

在 QC、聚类和人工确认注释完成后，比较 control、PAH 或其他条件之间的细胞类型/亚型相对比例。也可用 Milo 在连续表达空间中寻找不完全服从 cluster 边界的局部富集或减少状态。正式统计重复始终是样本或供体，不是细胞。

在运行前必须先写清楚分母。例如：

- 全肺对象以全部通过 QC 的细胞为分母：回答“EC 在捕获细胞中的相对比例是否变化”。
- 内皮富集对象以全部确认的 EC 为分母：回答“动脉、静脉、毛细血管亚型在 EC 内部的相对组成是否变化”。
- `selected_cell_types` 只保留指定父群后重新计算分母。不得把这类结果写成绝对组织细胞数、细胞生成或死亡率。

**两种输入方式**

1. `input.object`：带 raw counts、sample、condition 和正式 cell-type 标签的 Seurat `.rds/.qs`。Milo 必须使用这种输入，并要求对象已有明确命名的 reduction。
2. `input.counts_table`：UTF-8 TSV，至少包含 sample、condition、cell_type 和非负整数 `n_cells`。重复的 sample×cell_type 行会求和；缺失组合会补成零。适合复用既有汇总计数，不要求复制大型对象。

每个样本必须唯一对应一个 condition 和一组样本级 covariates。comparison 中正效应始终表示 numerator 相对 denominator 增加，但不同方法的效应尺度不能直接相加或平均。

配置模板：[config.example.json](modules/13-scrna-test-cell-abundance/references/config.example.json)。完整契约见 [input-output-contract.md](modules/13-scrna-test-cell-abundance/references/input-output-contract.md)。

**五种方法如何选择**

| 方法 | 实际调用 | 回答的问题 | 优点 | 主要不足 | 推荐角色 |
|---|---|---|---|---|---|
| propeller | `speckle::propeller.ttest` | 每个已注释群的样本比例是否改变 | 快、透明、支持协变量和 limma 经验贝叶斯；适合作为可复核基线 | 逐群检验；零比例和稀有群受转换影响；展示的 log2 平均比例比是描述性效应 | 常规主分析或敏感性分析 |
| sccomp | `sccomp_estimate` + `sccomp_test` | 在组成约束、过度离散和异常样本下，细胞群组成是否改变 | 稳健多元 Beta-binomial；不要求人为选参考群；可扩展到差异变异性 | 依赖 CmdStan；首次模型编译较慢；posterior FDR 不是 BH padj | 注释级组成的优先正式模型 |
| scCODA | `pertpy.tl.Sccoda` + NUTS | 相对一个参考群，哪些细胞群有可信组成改变 | 联合贝叶斯组成模型；适合稀疏变化；输出后验纳入概率 | 结论依赖参考群；NUTS 慢；必须检查诊断；credible 不是传统 P 值 | 小样本且参考群可解释时补充 |
| DCATS | `DCATS::dcats_GLM` | 在 Beta-binomial 模型下检验组成，可选校正注释误分类 | 可使用细胞类型相似度矩阵；支持协变量；通常较快 | 没有可信相似度矩阵时优势有限；极端零计数和小样本可能收敛不稳 | 注释不确定性/误分类敏感性分析 |
| Milo | `miloR` 邻域计数 + edgeR | 连续低维空间中的局部细胞状态是否富集/减少 | 不依赖硬 cluster；可发现亚型内部激活态或过渡态；样本感知 | 依赖 reduction、批次校正、k、d 和邻域抽样；邻域互相关；不等价于整体细胞类型比例 | 与注释级组成并行的局部状态分析 |

通常使用：

- 一般注释级组成：`sccomp + propeller`。
- 每组只有约 3–5 个独立样本且参考群可审计：再加 `sccoda`，保持参考敏感性分析开启。
- 相近亚型可能误分：再加 `dcats`，并提供有科学依据的 similarity matrix。
- 怀疑一个 cluster 内部存在 PAH 激活态或连续过渡：单独加 `milo`；不要拿 Milo 替代完整组成表。

更细的统计解释和优缺点见 [methods-and-interpretation.md](modules/13-scrna-test-cell-abundance/references/methods-and-interpretation.md)。实现复用各方法的官方包，不重新实现其统计模型。

**配置关键字段**

```json
{
  "input": {"object": "results/GSE/08_annotation/annotated_object.qs"},
  "metadata": {
    "sample": "sample_id",
    "condition": "condition",
    "cell_type": "annotation_fine",
    "covariates": []
  },
  "comparisons": [
    {"id": "pah_vs_control", "numerator": "pah", "denominator": "control"}
  ],
  "analysis": {
    "methods": ["sccomp", "propeller", "sccoda"],
    "denominator": {
      "mode": "selected_cell_types",
      "include": ["Arterial_EC", "Venous_EC", "Capillary_EC_general", "Capillary_EC_aerocyte"],
      "description": "Relative abundance among confirmed vascular endothelial cells"
    },
    "min_samples_per_group": 3,
    "min_cells_per_sample": 20,
    "fdr": 0.05,
    "random_seed": 154959
  }
}
```

`all_input_cells` 不需要 `include`，但仍必须填写 `description`。Milo 还必须填写 `method_options.milo.reduction/k/d/prop`；scCODA 必须明确 reference 策略；DCATS 的 similarity matrix 必须是行列名与细胞类型一致的方阵。

**运行**

```bash
python3 ~/.codex/skills/13-scrna-test-cell-abundance/scripts/check_dependencies.py \
  --skill 13-scrna-test-cell-abundance \
  --pixi-root /home/faz_laptop/projects/scrna_envs

python3 ~/.codex/skills/13-scrna-test-cell-abundance/scripts/run.py \
  --config config/13_cell_abundance.json

python3 ~/.codex/skills/13-scrna-test-cell-abundance/scripts/run.py \
  --config config/13_cell_abundance.json --execute
```

sccomp、scCODA 或多方法运行建议交给前述 tmux supervisor。`07-cell-abundance` 环境的首次部署命令为：

```bash
python3 scripts/manage_environments.py --target ~/projects/scrna_envs \
  --profile 07-cell-abundance --apply --install
```

环境文件和 `pixi.lock` 固定 R/sccomp/DCATS/Milo、CmdStan 以及 Python/pertpy/scCODA 依赖；`supplemental-r.json` 另行固定 CmdStanR 和补装依赖。已有配置加 `--force` 后先备份；skill 自己不会在分析运行时安装或升级包。

**主要输出**

根目录始终保留：

- `sample_cell_counts.tsv`、`sample_cell_proportions.tsv`：完整样本×细胞类型计数和比例。
- `design_audit.tsv`：每个样本的条件、协变量、输入细胞数、分母细胞数和最低细胞数检查。
- `cell_type_eligibility.tsv`：每群总细胞数、存在的样本数和达到最低细胞数的样本数。
- `task_status.tsv`：每个 comparison×method 的 completed、failed、missing_dependency、invalid_design 等状态。
- `all_method_results.tsv`：所有成功方法的完整标准化长表；`significant_method_results.tsv` 只是筛选视图。
- `method_concordance.tsv`：按细胞类型记录 `supported/partial/discordant/not_supported`；scCODA 多个参考敏感性运行只算一个方法证据。
- `sample_composition.pdf`、`cell_type_proportions_by_condition.pdf`、`sample_proportion_heatmap.pdf`：自动分页、样本点带标签的描述图。
- `_provenance/session_info.txt`、`_provenance/run.log`、`_provenance/run_manifest.json`。

每个 `comparisons/<comparison>/<method>/` 还保留官方原始结果、完整标准表、显著子表和分页 `effect_summary.pdf`。scCODA 额外保存逐参考结果与 posterior diagnostics；sccomp 保存抽样/Pathfinder 产物；DCATS 保存系数和似然比；Milo 保存完整 neighborhood 表及 DA 图，可配置是否保存 Milo 对象。

**如何解释跨方法结果**

- `supported`：至少两种不同方法达到各自证据阈值且效应方向一致。
- `partial`：仅一种方法达到阈值。
- `discordant`：达到阈值的方法方向冲突，应优先审计分母、零计数、参考群、异常样本和模型诊断。
- `not_supported`：本次方法均未达到阈值；不等同于证明“绝对无变化”。

propeller/DCATS 的调整 P 值、sccomp posterior FDR、scCODA posterior inclusion/credible、Milo spatial FDR 是不同统计证据。汇总表只比较方向和是否达到各自阈值，不把数值伪装成同一尺度。

### 14-scrna-visualize-cell-composition：组成、比例与批次诊断可视化

用于把任意分类元数据列（cluster、人工确认注释、cell state 或其他字段）按样本、condition 和 batch 展示。默认生成样本级 100% stacked bar、比例 dot plot、sample-by-category heatmap、细胞计数伴随图和可选 UMAP 诊断图。每个样本保留为一个观察单位，并记录分母、覆盖率和不可评估的 batch 字段。

该 skill 只做描述性展示和批次诊断，不执行正式丰度推断、不自动注释 cluster，也不把相对比例解释为绝对组织细胞数。正式组成检验使用 `13-scrna-test-cell-abundance`；整合方法比较使用 `05-scrna-benchmark-integration`。

配置模板：[config.example.json](modules/14-scrna-visualize-cell-composition/references/config.example.json)。

### 15-scrna-visualize-gene：目标基因固定风格可视化

用于展示一个或多个感兴趣基因。固定输出包括灰到深红的 FeaturePlot、按 cluster/注释分组的 dot plot、condition violin、每个生物学样本一个点的表达图、样本热图，以及在提供完整差异表时的目标基因效应图。输入不足时会在 `plot_status.tsv` 中记录原因并跳过，不机械生成无意义图。

该 skill 不重新标准化对象、不执行差异分析，也不把细胞当成生物学重复。正式差异结论来自 `11-scrna-run-differential-analysis` 的完整结果；pseudobulk normalized counts 可作为样本级表达图的优先数据源。

配置模板：[config.example.json](modules/15-scrna-visualize-gene/references/config.example.json)。

### 16-scrna-discover-programs：cNMF 基因表达程序发现

从未校正 raw counts 发现共同表达的基因程序，并估计每个细胞的 usage。支持 Seurat RDS/QS 和明确指定方向的 Matrix Market + features/barcodes/metadata；不预设 program 与 cluster 或疾病一一对应。

配置模板：[config.example.json](modules/16-scrna-discover-programs/references/config.example.json)。默认 `workflow.action=discover` 扫描多个 k，输出稳定性/重构误差并等待选 k。确认后在同一配置中设 `workflow.action=consensus`、`workflow.selection_reason` 和 `cnmf.consensus_k`，复用已有 factorization。用户已明确指定导出 k 时，可用 `action=run` 一次执行。

```bash
python3 ~/.codex/skills/16-scrna-discover-programs/scripts/check_dependencies.py --config config/16_cnmf.json
python3 ~/.codex/skills/16-scrna-discover-programs/scripts/run.py --config config/16_cnmf.json
python3 ~/.codex/skills/16-scrna-discover-programs/scripts/run.py --config config/16_cnmf.json --execute
```

输出包含 k-selection 图表、各 k 的 raw/fractional usage、gene spectra、top genes、program GMT、样本/细胞类型 usage 汇总、已有 embedding 上的程序展示和人工命名审阅表。可选本地 GMT 进行功能 ORA；完整结果、覆盖和背景基因均保留。它不自动推断疾病特异性，不执行正式 condition 检验或混合模型方差分解。

输入对象不变，旧输出不覆盖。选 k 后复用前校验输入、参数、版本和结果文件的哈希；执行记录和 native cNMF 中间数据位于 `_provenance/`。详见 [discovery-contract.md](modules/16-scrna-discover-programs/references/discovery-contract.md)。

## 五、版本 2 到版本 3 的名称迁移

版本 3 保留既有科学计算，同时重新划分职责并增加 QC 过滤和独立富集入口：

| Version 2 | Version 3 |
|---|---|
| `04-scrna-preprocess-and-cluster` | `06-scrna-preprocess-and-cluster` |
| `06-scrna-find-cluster-markers` | `07-scrna-find-cluster-markers` |
| `07-scrna-annotate-cells` | `08-scrna-annotate-cells` |
| `08-scrna-analyze-subset` | `09-scrna-export-subset` |
| `09-scrna-score-programs` | `10-scrna-score-programs` |
| `10-scrna-run-differential-analysis` | `11-scrna-run-differential-analysis` |

新增：

- `04-scrna-apply-qc-filter`：复用项目中已经验证的逐细胞决策表过滤模式。
- `12-scrna-run-pathway-enrichment`：复用原差异分析中的富集实现，提供独立入口。
- `13-scrna-test-cell-abundance`：新增样本感知的注释级组成与 Milo 邻域丰度分析；没有删除或替代既有差异表达、富集和可视化输出。
- `14-scrna-visualize-cell-composition`：新增 cluster/注释/状态组成展示和 sample、condition、batch 诊断图。
- `15-scrna-visualize-gene`：新增固定风格的 FeaturePlot、分组表达、样本表达、热图和已有 DE 结果高亮图。

迁移没有删减既有 DE、marker、subset、program scoring 和 enrichment 的完整计算表。旧版安装目录不应与新版并存，否则相同任务可能被重复或错误路由。

## 六、开发、验证和打包

共享 Python/R 运行时代码只维护在 `toolkit/`。各 skill 的最小运行时由 [release/runtime-manifest.json](release/runtime-manifest.json) 声明，安装和打包时自动注入；不要直接编辑安装后的生成副本。

基础验证：

```bash
python3 scripts/validate_runtime_manifest.py
python3 scripts/smoke_install.py \
  --quick-validate ~/.codex/skills/.system/skill-creator/scripts/quick_validate.py
python3 tests/test_tmux_runner.py
```

完整 fixture E2E：

```bash
python3 tests/e2e/run_fixture_e2e.py
python3 tests/e2e/compare_deliverables.py test-output/e2e
```

统计契约专项回归使用已部署 `06-deg-analysis` 环境的 Rscript，运行 `tests/test_differential_statistics.R` 和 `tests/test_enrichment_statistics.R`；它们分别验证真实 DESeq2 的检验状态、VST、重复数提示，以及真实 GO ORA 背景和 GSEA 排序传递。

生成 `.skill` 包：

```bash
python3 scripts/package_skills.py --output dist
```

确定性 fixture 生成器位于 `tests/fixtures/create_fixture.R`，包含 80 个细胞、4 个样本、2 个 condition、2 个 batch、2 个 cell type、2 个 cluster、整数 counts、QC metadata 和 UMAP。测试必须保证 fixture 运行前后 SHA-256 不变。

仓库同步、发布门禁和 tag 规则见 [AGENTS.md](AGENTS.md)。

本机路径和开发主机可记录在忽略的 `local-development.json`，模板见 [local-development.example.json](local-development.example.json)。该文件只记录本机约定；不覆盖运行配置，也不自动选择发布目的地。


### 17-scrna-infer-grn：GRN 推断与 regulon 活性

从 Seurat RDS/QS 或 raw matrix bundle 运行 GRNBoost2 → cisTarget motif 筛选 → 单细胞 AUCell。支持明确选择单细胞推断，或使用已审阅成员列聚合 metacell；metacell 默认按样本及已有细胞类型拆分，保留原细胞映射、大小及纯度记录。聚类及分辨率扫描交给 06。

配置模板：[config.example.json](modules/17-scrna-infer-grn/references/config.example.json)。默认 `action=prepare` 导出并审查输入/资源覆盖；审阅后设 `action=infer` 和 `workflow.review_reason`，复用 SHA256 绑定的输入。已确定全流程参数可设 `action=run`。分析使用独立的 `04-grn` 公共环境，数据库由配置引用，不随 skill 打包或自动下载。

```bash
python3 ~/.codex/skills/17-scrna-infer-grn/scripts/check_dependencies.py --config config/17_grn.json
python3 ~/.codex/skills/17-scrna-infer-grn/scripts/run.py --config config/17_grn.json
python3 ~/.codex/skills/17-scrna-infer-grn/scripts/run.py --config config/17_grn.json --execute
```

主要输出为候选 TF-target 边、原生 motif 表、regulon 靶基因/权重/GMT、细胞 × regulon 活性、样本描述性汇总及 `handoff.json`。主流程完成后，可用 [GRN 复核入口](skills/11-scrna-infer-grn/references/review.md) 单独分析群体特异性、样本效应、方差、网络模块、功能关联和靶基因。原网络与复核结果分开保存。默认后端为 `standard`，Linux 上的 pySCENIC 0.12.1 可在准备前指定 `grn.backend=linux_fork`。详见 [grn-contract.md](modules/17-scrna-infer-grn/references/grn-contract.md)。

所有 scRNA skill 的图形默认只输出 PDF；`output.figure_format=png` 可改用 PNG，但不会同时生成两种格式。多页图优先使用 PDF；不绘图的步骤仍不生成图。

## Augur 响应优先级

[18-scrna-prioritize-perturbation](modules/18-scrna-prioritize-perturbation/GUIDE.md) 使用原生 pertpy Augur，对两个条件之间更易从表达谱区分的细胞类型排序。输出完整 AUC、每折/每次抽样结果、特征重要性、样本/QC/批次审计及不满足条件的细胞类型。它采用细胞级 CV，同一样本细胞可能同时进入训练和测试集，因此排名是探索性的，不是绝对扰动强度或供体级显著性；不替代 13 的相对丰度或 11 的样本级差异分析。默认不执行 SCPA、差异优先级置换或供体分块验证。
