# 快速开始（pixi 版）

这份说明只回答三件事：怎样用 **pixi** 安装环境、基因组和其它输入填在配置的哪几个字段、怎样三步跑出引物表。更细的 01–07 阶段说明见 [docs/usage_guide.html](docs/usage_guide.html)。

## 1. 用 pixi 安装环境

本仓库以 pixi 为默认环境，不需要再自己建 venv 或执行 `pip install`。

如果还没有 pixi，先安装（macOS / Linux）：

```bash
curl -fsSL https://pixi.sh/install.sh | bash
# 按提示把 ~/.pixi/bin 加入 PATH 后，重新打开终端
```

然后进入本仓库根目录：

```bash
pixi install
pixi run test
```

`pixi install` 会安装 Python 3.10–3.12 和引物设计依赖 `primer3-py`（来自 PyPI，不是 conda 里的 `primer3` 命令行工具）。默认环境很轻。

可选的完整环境会额外安装 bioconda 的 `blast` 和 `bedtools`（本流程默认不用，只在配置里预留了路径）：

```bash
pixi install -e full
```

**MFEprimer** 目前 bioconda 没有可用的 4.5.x 包装。请从 [官方 Release](https://github.com/quwubin/MFEprimer-3.0/releases) 下载二进制，放到 `PATH`，或在配置里把 `specificity.mfeprimer_exe` 写成绝对路径。没有也可以跑：把 `specificity.method` 保持为 `"auto"`，流程会改用内置电子 PCR。

第一次 `pixi install` 成功后，建议把生成的 `pixi.lock` 提交进仓库，方便别人复现同一环境。

## 2. 基因组和其它输入填在哪里

先复制一份模板，例如 `configs/example_general_plant.json`（小基因组可用 `configs/rice_small_genome_example.json`，大基因组可用 `configs/ophiopogon_example.json`），再改下面这些字段。

**必须改：**

| 配置项 | 含义 |
| --- | --- |
| `inputs.fasta` | **基因组 FASTA 路径**（唯一必填输入，可为 `.gz`；大基因组建议先解压） |
| `project.output_dir` | 结果输出目录 |
| `project.marker_prefix` | 位点 ID 前缀，如 `SSR`、`OsSSR`、`OPL` |
| `project.species_label` | 物种名称，写进报告用 |
| `project.name` | 项目名（可选但建议改） |

**可选输入：**

| 配置项 | 含义 |
| --- | --- |
| `inputs.gff` | GFF3/GTF 注释；没有就填 `null`（流程会继续跑，位点记为 `no_annotation`） |
| `inputs.te_annotation` | TE / 重复注释（BED，或 EDTA/RepeatMasker 风格 GFF）；没有就填 `null` |
| `inputs.te_annotation_format` | 注释格式，默认 `"auto"` |
| `inputs.existing_misa` | 已有 MISA 结果（文件或目录）；没有就填 `null` |
| `inputs.existing_ssr_table` | 已有 SSR 位点表；若提供，阶段 02 会优先用它，不再扫描基因组 |

注意：这些字段名就是上面这些（例如 TE 注释是 `inputs.te_annotation`，不是 `te_bed`；MISA 结果是 `inputs.existing_misa`，不是 `misa_file`）。相对路径中，输入文件相对于**配置文件所在目录**解析，`project.output_dir` 若是相对路径则相对于**当前工作目录**。

**单机 vs Slurm 的关键开关：**

| 配置项 | 建议 |
| --- | --- |
| `specificity.method` | 单机用 `"auto"`（有 MFEprimer 就用，没有就用内置电子 PCR）；也可显式写成 `"builtin"` 或 `"mfeprimer"` |
| `slurm.enabled` | 单机请设为 `false`；只有要生成 Slurm 数组脚本时才设为 `true` |
| `specificity.submit_slurm` | 默认 `false`；与 `slurm.enabled` 类似，打开后走待提交脚本路径 |
| `slurm.partition` | 仅在启用 Slurm 时填写分区名，例如 `"normal"` |
| `slurm.python_exe` | 启用 Slurm 时写成 pixi 环境解释器，例如 `<仓库>/.pixi/envs/default/bin/python` |
| `specificity.mfeprimer_exe` | MFEprimer 可执行文件名或绝对路径，默认 `"mfeprimer"` |

精简示例（只列出起步必看的字段）：

```json
{
  "project": {
    "name": "my_plant_ssr",
    "marker_prefix": "SSR",
    "species_label": "My species",
    "output_dir": "results",
    "threads": 4
  },
  "inputs": {
    "fasta": "/path/to/genome.fa",
    "gff": "/path/to/annotation.gff3",
    "te_annotation": null,
    "te_annotation_format": "auto",
    "existing_misa": null,
    "existing_ssr_table": null
  },
  "specificity": {
    "method": "auto",
    "mfeprimer_exe": "mfeprimer"
  },
  "slurm": {
    "enabled": false,
    "partition": ""
  }
}
```

其它参数（引物 Tm、抽样数量、间距等）可先保留模板默认值。

## 3. 三步跑起来

**第一步：复制配置并改路径。**

```bash
cp configs/example_general_plant.json my_species.json
```

打开 `my_species.json`，至少改 `inputs.fasta` 和 `project.output_dir`，有注释就填 `inputs.gff`，没有就保持 `null`。

**第二步：一键运行。**

```bash
pixi run run --config my_species.json --stages all
```

第一个 `run` 是 pixi 的子命令，第二个 `run` 是仓库任务（实际执行 `python run_pipeline.py`）。

**第三步：去输出目录拿最终引物表。**

结果在配置里的 `project.output_dir`（上面示例是 `results/`）：

- `results/06_panels/panel_96well_ready.tsv`：第一轮 PCR 推荐用这张（已排 96 孔）
- `results/06_panels/panel_tier1_strict.tsv`：最严格金标准
- `results/06_panels/panel_tier2_balanced.tsv`：实用平衡版（默认最多 200 对）
- `results/06_panels/validation.json`：选板校验（先看 `ok`）
- `results/SUMMARY_REPORT.md`：中文总结

下单合成时，用表里的 `forward_5to3` 和 `reverse_5to3` 两列。
