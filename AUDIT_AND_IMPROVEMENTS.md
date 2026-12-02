# 旧脚本审查与通用流程改进说明

审查范围（均只读，未改写）：

- `scripts_v2_20261108/`
- `scripts_full_5405_20261109/`
- `SSR_panel_refine_v1_20261109/`
- `results_20261108/optimized_v2_local/scripts/`
- `results_20261108/optimized_v2_local/server_redesign_ready/`

下面每一条都对应到旧文件中的具体问题，以及新流程 `plant_ssr_pipeline/` 的修法。

## 1. 物种与路径硬编码

| 问题 | 旧代码位置 | 新流程如何修 |
| --- | --- | --- |
| 基因组、注释、工程根目录全部写成崖州湾绝对路径 | `scripts_v2_20261108/01_reference.py` 等几乎每个脚本的 `ROOT` / `GENOME`；`server_redesign_ready/settings.py`；`SSR_panel_refine_v1_20261109/settings.py` | 全部进入 JSON 配置的 `inputs.*` 与 `project.output_dir`，相对路径相对配置文件解析 |
| 位点 ID 前缀写死为 `OPL_` | `scripts_v2_20261108/03_statistics.py`：`ssr_id = f'OPL_{chrom}_SSR...'` | `project.marker_prefix`，任意物种可改 |
| Air 本机路径写死 | `optimized_v2_local/scripts/optimize_existing_panel.py` 的 `PROJECT = Path("/path/to/project")` | 配置或命令行 `--output` / `--primers` |
| 临时目录前缀带 `OPL_` | `05_specificity_v5.py`、`03_mfe_group.py` | 使用中性的 `plant_ssr_<group>_` |
| Python / MISA / MFEprimer / sbatch 路径写死 | `settings.py`、`03_mfe_group.sbatch` | `specificity.mfeprimer_exe`、`slurm.python_exe`、`slurm.sbatch_exe`，也可用 PATH |

## 2. 染色体命名与分组写死为黑麦冬 18+6

| 问题 | 旧代码位置 | 新流程如何修 |
| --- | --- | --- |
| 只把 `chr` + 纯数字当作染色体，例如 `re.fullmatch(r'chr\d+', c)` | `01_reference.py`、`04_design.py`、`05_specificity_v5.py`、`03_mfe_group.py`、`01_sample_eligible.py` 的 `chrom_is_placed` | 识别 `chr01`、`Chr1`、`chr1A`、`LG04`、`1A` 等；可用正则或显式名单覆盖 |
| `chrUn*`、scaffold、contig 没有通用分类 | 同上，非 `chr\d+` 一律 unplaced | 可配置的 unplaced 正则；scaffold-only 组装会把长序列升为 `principal_scaffold` 用于选板，不再直接失败 |
| MFEprimer **固定 19 组**（18 条染色体各一组 + 全部 unplaced 一组） | `05_specificity_v5.py` 的 `groups = [(c, [c]) for c in lengths if re.fullmatch(r'chr\d+', c)]` 再 `append(('unplaced', ...))`；`03_mfe_group.sbatch` 写死 `#SBATCH -a 0-18%4`；README 也写“19 个数组任务” | `plan_index_groups()`：基因组 < 阈值（默认 1 Gb）**单索引**；≥ 阈值按 `max_group_bp` 做 first-fit decreasing 装箱。一条超长序列独占一组。组数完全由数据决定 |
| 染色体长度写死，96 孔配额按黑麦冬 chr01–chr18 | `ssr_score.py` 的 `CHROMOSOMES` 与 `CHROM_LENGTH`；`optimize_existing_panel.py` 的 `ninety_six_quotas()`；`06_select_panels.py` | 从 FASTA 或引物表推断长度，再按长度加权分配配额 |
| `flag_not_chromosome` / `pass_tier1_quality` 要求 `chrom in CHROMOSOMES`（只有 18 个名字） | `ssr_score.py` | 改为配置或分类得到的 placed 序列集合 |

## 3. 植物基因组与注释的坑

| 问题 | 旧代码位置 | 新流程如何修 |
| --- | --- | --- |
| 必须有 GFF3，且必须存在 `gene` 特征，否则 `assert features['gene'] > 0` | `01_reference.py` | 注释可选；无注释时继续，标记 `no_annotation` |
| 只认 `gene`，许多植物注释只有 `mRNA`/`transcript` | `03_statistics.py`：`if a[2] == 'gene'` | 默认 gene / ncRNA_gene / pseudogene，必要时回退 mRNA / transcript / CDS |
| 不支持 `.gz` 输入 | 所有脚本直接 `Path.open` | `open_text()` 自动识别 `.gz` |
| FASTA 一律 `.upper()`，**完全丢掉软掩蔽信息** | `01_reference.py` 计 N 时 upper；`04_design.py`、`01_sample_eligible.py` 取序列后 `.upper()` | 01 阶段统计小写碱基；设计默认 `PRIMER_LOWERCASE_MASKING=1`，并拒绝落在小写区的引物 |
| TE / RepeatMasker / EDTA 几乎没接上 | `settings.py` 里 `REPEAT_BED = None`，且从未成为默认流程 | 可选 TE BED/GFF，过滤侧翼重叠，并输出 `te_regions.bed` |
| 新组装没有染色体名字就会被全部当成 unplaced，选板逻辑易空 | 见上 | `principal_scaffold` 回退 |

## 4. SSR 识别与引物设计

| 问题 | 旧代码位置 | 新流程如何修 |
| --- | --- | --- |
| 强依赖 MISA Perl + FIFO，本机没有 Perl/MISA 就无法扫描 | `02_misa.py` | 内置精确扫描器（阈值与 MISA 一致：默认 2 nt≥6，3–6 nt≥5，复合间隔 100，默认不做单核苷酸）；也可导入 `.misa` 或已有 TSV |
| 原设计 `PRIMER_NUM_RETURN=1`，每个位点只出 1 对 | `scripts_v2_20261108/04_design.py` | 默认 5 对，质控后再每位点最多送 2 对做全基因组检查（可配置） |
| 原设计发夹/二聚体阈值 47 °C、ΔTm ≤ 2 °C，过松 | 同上 `PARAMS` | 默认发夹/二聚体 35 °C，ΔTm ≤ 1.0 °C，产物 130–280 bp |
| 后来 `server_redesign_ready` 已收紧参数，但仍绑死物种路径 | `02_design_primers.py` + `settings.py` | 参数进入通用配置 |

## 5. 评分、间距与选板

| 问题 | 旧代码位置 | 新流程如何修 |
| --- | --- | --- |
| `scripts_full_5405` 的评分被 5-mer 基因组频率主导，特异性区分度差 | `05_score.py` 及相关 `04_rank*.py` | 新评分明确**不再使用 5-mer 项**（沿用后来 `ssr_score.py` 的罚分结构，并写成可配置） |
| 第一轮 top500 **没有最小间距**，出现扩增子重叠（如 chr18 两对重叠 116 bp） | 原 `04_design.py` 只按物理分箱抽 500 对，未做 overlap/spacing 约束 | `greedy_spaced()` 强制消除重叠，并执行最小间距 |
| 间距写死 2 Mb，对水稻/拟南芥过大 | `settings.py`：`MIN_SPACING_BP = 2_000_000` | `"auto"` 按基因组大小缩放，也可手动指定 |
| 没有通用的 96 孔排板与 validation | 仅黑麦冬本地优化脚本有 | `panel_96well_ready.tsv` + `validation.json`（重叠、间距、重复 ID 都会检查） |

## 6. 执行可移植性、健壮性与可复现

| 问题 | 旧代码位置 | 新流程如何修 |
| --- | --- | --- |
| Slurm 分区 `comput6`、数组 `0-18`、日志路径全部写死 | `03_mfe_group.sbatch` | 由 `slurm.*` 生成脚本 |
| 同一功能多份近重复脚本（v3/v4/v5，`04_rank_r2`–`r5`，`07_summary_r2`）难以维护 | `scripts_v2_*`、`scripts_full_5405_*` | 单一模块化包 + 7 个阶段脚本 + `run_pipeline.py` |
| 多数脚本未设置 `csv.field_size_limit`，长行可能崩溃；只有个别 verify 脚本设了 10,000,000 | `06_verify_r2.py` 等 | 导入 `io_utils` 时即平台安全地抬高限额 |
| 输入没有 SHA-256 溯源（仅后来的本地优化脚本对 top500 做了指纹） | `optimize_existing_panel.py` | 01 阶段对 FASTA/GFF/TE 写 `provenance.json` |
| “输出目录已存在则停止”只能防覆盖，不能在成功后跳过重跑 | 各 `OUT.mkdir()` | `_COMPLETE.json` 幂等跳过，`--force` 才重跑；不完整目录拒绝静默覆盖 |
| 特异性 v5 还硬编码复用作业 77087/77088 的 chr01–chr05 结果 | `05_specificity_v5.py` 前 30 行附近 | 删除这类一次性命中的作业号逻辑 |
| `03_mfe_group.py` 用 `rsplit('_', 1)` 解析产物 ID 的残代码与 `pair_ID` 中的下划线冲突 | 文件中先 `rsplit` 后又定义 `base_id` | 统一按 `_fp` / `_rp` 后缀剥 ID |
| `01_sample_eligible.py` 侧翼其他 SSR 检查写了一段无效的线性扫描（`left_hit` 计算后丢弃），再另做 bisect | 约 127–177 行 | 用合并区间 + 二分重叠判断一次完成 |
| 默认不能在“没有 MISA、没有 MFEprimer、没有注释、没有染色体名”的情况下跑通 | 整个 v2 流程 | 内置扫描器 + 内置电子 PCR + 可选注释 + scaffold 回退，本机即可做通小规模测试 |

## 7. 仍然需要集群工具的部分（未假装已在本机完成）

- **MFEprimer** 全基因组电子 PCR（尤其是多 Gb 基因组）仍建议在服务器上跑。本机若未安装，`method=auto` 会改用内置精确电子 PCR，这对小基因组和合成测试足够，但不能等同于 MFEprimer 的错配/Tm 模型。
- **Slurm 提交**只生成可配置的数组脚本；是否提交由用户在服务器上决定。
- **BLASTn** 在配置中预留了可执行文件名，本版本的默认路径走 MFEprimer / 内置电子 PCR，没有把 BLAST 做成静默默认。

## 8. 没有改动的旧文件

先前项目中的旧结果目录、专用脚本、引物表、总结和流程图均保持原样，未纳入本仓库。本仓库只包含通用流程本身。
