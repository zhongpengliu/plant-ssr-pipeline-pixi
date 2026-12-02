# 植物全基因组 SSR 标记开发通用流程（pixi 版）

这是一套**不绑定单一物种**、并以 **pixi 作为默认环境** 的植物全基因组 SSR（微卫星）标记开发与引物优化流程。水稻、拟南芥等小基因组，小麦、玉米、黑麦冬、百合等重复序列丰富的大基因组，以及只有 scaffold / contig 的新组装，都可以用同一套命令跑通。

本仓库所有安装和运行命令都以 pixi 为准：`pixi install`、`pixi run test`、`pixi run run --config ...`。运行时只会写入配置中指定的 `project.output_dir`，不会改写既有项目中的旧分析结果。

想先快速把基因组路径填进配置并跑起来，请看 **[快速开始](QUICKSTART.md)**（写清了 `inputs.fasta` 等字段该填在哪）。

同一套流程的 pip / venv 版见 [zhongpengliu/plant-ssr-pipeline](https://github.com/zhongpengliu/plant-ssr-pipeline)。本仓库与它对齐功能，但默认环境和文档命令全部改为 pixi。

## 分析流程图

![植物全基因组 SSR 标记开发与优化通用流程图](docs/plant_ssr_workflow.png)

完整的使用说明（环境安装、输入与输出目录、01–07 各阶段逻辑、选板与排错）见 **[使用流程指南](docs/usage_guide.html)**。该页是单文件、无外部依赖，可在本地用浏览器直接打开。

## 功能概览

1. 基因组与注释质控（支持 `.fa` / `.fa.gz`、可选 GFF3/GTF，也可完全不提供注释）
2. SSR 识别：内置与 MISA 阈值一致的精确扫描器；也可直接导入已有 MISA 结果或位点表
3. 预筛 + 按染色体/scaffold 物理分箱分层抽样（可富集基因区、偏好三/四核苷酸）
4. Primer3 多候选设计（默认每位点最多 5 对）与植物常用热力学阈值
5. 全基因组特异性：小基因组单索引，大基因组按序列长度动态装箱分组（**不会写死 19 组**）；本地并行或生成 Slurm 数组；无 MFEprimer 时用内置电子 PCR
6. 多维评分（不再使用 5-mer 背景计数）、自动或可配置间距、均衡选板、96 孔排板
7. 根据真实结果生成中文 `SUMMARY_REPORT.md`

## 用 pixi 安装环境

本仓库需要 [pixi](https://pixi.sh/)。macOS / Linux 可先安装：

```bash
curl -fsSL https://pixi.sh/install.sh | bash
# 按提示把 ~/.pixi/bin 加入 PATH 后，重新打开终端
```

然后在仓库根目录执行：

```bash
pixi install
pixi run test
```

`pixi install` 会创建默认环境：Python 3.10–3.12，以及引物设计所需的 PyPI 包 `primer3-py`（不是 conda 里的 `primer3` 命令行工具）。默认环境很轻，不含 BLAST 或 bedtools。

可选的完整环境会额外从 bioconda 安装 `blast` 和 `bedtools`（本流程默认不调用它们，只在配置里预留了路径）：

```bash
pixi install -e full
```

可选工具 **MFEprimer** 目前不在 bioconda。请从 [官方 Release](https://github.com/quwubin/MFEprimer-3.0/releases) 下载 4.5.x 二进制，放到 `PATH`，或在配置里把 `specificity.mfeprimer_exe` 写成绝对路径。没有也可以跑：保持 `specificity.method` 为 `"auto"`，流程会改用内置电子 PCR。

在集群上把 `slurm.enabled` 设为 `true` 时，请把 `slurm.python_exe` 写成 pixi 环境里的解释器，例如：

```text
/path/to/plant_ssr_pipeline_pixi/.pixi/envs/default/bin/python
```

第一次 `pixi install` 成功后，建议把生成的 `pixi.lock` 一并提交，以便他人复现同一环境。`.pixi/` 目录已加入 `.gitignore`，不要提交。

## 基因组和其他输入填在哪

先复制一份示例配置，再改输入路径和标记前缀：

```bash
cp configs/example_general_plant.json my_species.json
```

| 配置项 | 是否必填 | 含义 |
| --- | --- | --- |
| `inputs.fasta` | **必填** | **基因组 FASTA 路径**（可为 `.gz`；大基因组建议先解压以便建立 `.fai`） |
| `project.output_dir` | **必填** | 结果输出目录 |
| `project.marker_prefix` | 建议改 | 位点 ID 前缀，例如 `OsSSR`、`OPL` |
| `project.species_label` | 建议改 | 物种名称，写进报告用 |
| `project.name` | 可选 | 项目名 |
| `inputs.gff` | 可选 | GFF3/GTF 注释；没有就设为 `null` |
| `inputs.te_annotation` | 可选 | RepeatMasker / EDTA 的 BED 或 GFF；没有就设为 `null` |
| `inputs.te_annotation_format` | 可选 | 默认 `"auto"` |
| `inputs.existing_misa` | 可选 | 已有 MISA 结果；没有就设为 `null` |
| `inputs.existing_ssr_table` | 可选 | 已有 SSR 位点表；若提供，阶段 02 会优先用它 |

相对路径中，输入文件相对于**配置文件所在目录**解析，`project.output_dir` 若是相对路径则相对于**当前工作目录**。更完整的字段说明见 [QUICKSTART.md](QUICKSTART.md)。

## 运行

```bash
pixi run run --config my_species.json --stages all
```

这里第一个 `run` 是 pixi 的子命令，第二个 `run` 是 `pixi.toml` 里定义的任务（实际执行 `python run_pipeline.py`）。后面的 `--config` 等参数会传给流程脚本。

也可分阶段运行：

```bash
pixi run python scripts/01_prepare_genome.py --config my_species.json
pixi run python scripts/02_find_ssrs.py --config my_species.json
pixi run python scripts/03_filter_and_sample.py --config my_species.json
pixi run python scripts/04_design_primers.py --config my_species.json
pixi run python scripts/05_check_specificity.py --config my_species.json
pixi run python scripts/06_score_and_select.py --config my_species.json
pixi run python scripts/07_report.py --config my_species.json
```

已完成的阶段会看到 `_COMPLETE.json` 后自动跳过；加 `--force` 才重跑。

### 只对已有引物表重新评分选板

```bash
pixi run run --config configs/example_general_plant.json \
  --stages 06,07 \
  --primers /path/to/primers.tsv \
  --output /path/to/new_output
```

引物表至少需要：`ID`、`chrom`、`start_1based`、`end_1based`、`motif`、`repeats`、`motif_length`、`forward_5to3`、`reverse_5to3`、`product_bp`、`amplicon_start_1based`、`amplicon_end_1based`、`predicted_amplicon_5to3`。若有 `unique_loci` / `exact_target` / `forward_seed_hits`，会一并用于筛选和评分。

## 小基因组与大基因组预设

| 预设 | 文件 | 适用 | 默认间距 | 特异性索引 |
| --- | --- | --- | --- | --- |
| 通用 | `configs/example_general_plant.json` | 先改路径即可 | `auto` | `<1 Gb` 单索引；`≥1 Gb` 动态装箱 |
| 水稻级 | `configs/rice_small_genome_example.json` | ~400 Mb | 500 kb | 通常单索引 |
| 黑麦冬级 | `configs/ophiopogon_example.json` | 多 Gb、有染色体命名 | 2 Mb | 动态分组（可配合 Slurm） |

`score.min_spacing_bp` 设为 `"auto"` 时：

- 基因组 < 200 Mb（拟南芥量级）→ 100 kb
- < 800 Mb（水稻量级）→ 500 kb
- < 2 Gb → 1 Mb
- ≥ 2 Gb → 2 Mb
- 染色体/序列中位长 < 5 Mb 时，再按序列长度缩小，避免小测试基因组被 2 Mb 间距掏空

也可直接写成整数，例如 `2000000`。

## 本地运行与 Slurm

- **本地**：`specificity.method` 设为 `auto` 或 `builtin`。`auto` 会在能找到 `mfeprimer` 时使用它，否则退回内置电子 PCR（适合小基因组和测试）。
- **Slurm**：在配置里填写

```json
"slurm": {
  "enabled": true,
  "partition": "你的分区名",
  "account": "",
  "cpus": 4,
  "mem": "128G",
  "time": "12:00:00",
  "array_max_parallel": 4,
  "python_exe": "/path/to/plant_ssr_pipeline_pixi/.pixi/envs/default/bin/python"
}
```

分区、账户、CPU、内存全部由配置生成，脚本里没有写死的服务器路径。数组长度等于**动态分组数**，不是固定的 `0-18`。

## 植物基因组相关设计

- **染色体命名**：识别 `chr01`、`Chr1`、`chr1A`、`LG04`、`1A` 等；`chrUn`、`contig`、`scaffold`、`Super_scaffold` 视为未锚定。可用 `genome.chromosome_names` 或 `chromosome_name_regex` 覆盖。
- **无染色体水平组装**：不会报错退出，长度超过阈值的序列会标为 `principal_scaffold`，选板按这些序列均衡分配。
- **无注释**：`inputs.gff` 为空时继续运行，`gene_region=no_annotation`。
- **注释格式**：GFF3/GTF，可 `.gz`。默认找 `gene`/`ncRNA_gene`/`pseudogene`；若没有 gene 特征，自动回退到 `mRNA`/`transcript`/`CDS`。
- **软掩蔽**：统计 FASTA 小写碱基；设计时默认打开 `PRIMER_LOWERCASE_MASKING`，避免引物落在小写区。可选排除侧翼软掩蔽或 TE 区间。
- **TE 注释**：可选 BED 或 EDTA/RepeatMasker 风格 GFF。

## 主要输出

```
<output_dir>/
  01_prepare/sequences.tsv  genome_stats.json  provenance.json
  02_ssr/all_ssr_loci.tsv   ssr_statistics.json
  03_sample/sampled_loci.tsv
  04_design/designed_all_pairs.tsv  designed_for_specificity.tsv
  05_specificity/specificity_audit.tsv  final_specific_primers.tsv  group_manifest.tsv
  06_panels/all_scored.tsv  panel_tier1_strict.tsv
             panel_tier2_balanced.tsv  panel_96well_ready.tsv  validation.json
  SUMMARY_REPORT.md
  pipeline.log
```

## 配置要点

- `ssr.min_repeats`：默认 2 nt ≥ 6，3–6 nt ≥ 5，默认不做单核苷酸
- `primers`：Tm 57–62 °C（最优 60）、ΔTm ≤ 1.0 °C、发夹/二聚体 ≤ 35 °C、产物 130–280 bp、`PRIMER_NUM_RETURN=5`
- `specificity.small_genome_threshold_bp` 与 `max_group_bp` 控制索引切分
- `score.gene_bonus` 默认 +2，仅作加分，不是硬性过滤

## 故障排除

- **找不到 FASTA / GFF**：路径按配置文件所在目录或绝对路径解析，请检查 `inputs.*`
- **没有设计成功的引物**：放宽 `filter.design_min_repeats` 或侧翼复杂度阈值，或检查软掩蔽是否把侧翼几乎全部掩住
- **提示未安装 primer3-py**：先在仓库根目录执行 `pixi install`，再用 `pixi run ...` 启动，不要用系统自带的 `python3`
- **MFEprimer 不存在**：把 `specificity.method` 设为 `builtin`，或安装后再设 `mfeprimer_exe`
- **阶段目录已存在但不完整**：加 `--force`，或换一个 `output_dir`
- **大基因组 gzip FASTA 很慢**：内置读取会对 `.gz` 全载入内存。请先解压并建立 `.fai`
- **选板数量不足 96**：唯一位点或间距限制下可能凑不满，以 `validation.json` 中的实际条数为准

## 测试

```bash
pixi run test
pixi run python tests/test_pipeline.py \
  --skip-smoke \
  --real-top500 /path/to/top500_primers.tsv \
  --real-output tests/out_real_check
```

`pixi run smoke` 与 `pixi run test` 相同，都会跑单元测试和内置的端到端冒烟测试。旧结果只读，真实 top500 检查的输出只写到 `tests/out_real_check/`。

更细的旧脚本审查见同目录 `AUDIT_AND_IMPROVEMENTS.md`。
