"""Write a Chinese Markdown summary from real output files and validation.json."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Optional


def _load(path: Path) -> Optional[Any]:
    if not path.is_file():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _fmt(n) -> str:
    if n is None:
        return "—"
    if isinstance(n, float):
        if n >= 100:
            return f"{n:,.1f}"
        return f"{n:.4g}"
    if isinstance(n, int):
        return f"{n:,}"
    return str(n)


def write_summary_report(cfg: dict, out_path: Path, extra: Optional[dict] = None) -> Path:
    out = Path(cfg["project"]["output_dir"])
    species = cfg["project"].get("species_label") or cfg["project"].get("name") or "未指定物种"
    prefix = cfg["project"].get("marker_prefix") or "SSR"
    g01 = _load(out / "01_prepare" / "_COMPLETE.json") or {}
    g02 = _load(out / "02_ssr" / "_COMPLETE.json") or {}
    g03 = _load(out / "03_sample" / "_COMPLETE.json") or {}
    g04 = _load(out / "04_design" / "_COMPLETE.json") or {}
    g05 = _load(out / "05_specificity" / "_COMPLETE.json") or {}
    g06 = _load(out / "06_panels" / "validation.json") or _load(out / "06_panels" / "_COMPLETE.json") or {}
    extra = extra or {}

    lines = [
        f"# 植物全基因组 SSR 标记开发报告",
        "",
        f"- 项目名称：{cfg['project'].get('name')}",
        f"- 物种标签：{species}",
        f"- 标记前缀：{prefix}",
        f"- 配置文件：{cfg.get('_config_path', '')}",
        f"- 输出目录：{out}",
        "",
        "## 1. 参考基因组质控",
        "",
    ]
    stats = g01.get("stats") or extra.get("genome_stats") or {}
    if stats:
        lines += [
            f"- 序列数：{_fmt(stats.get('n_sequences'))}，总长 {_fmt(stats.get('total_bp'))} bp，N50 {_fmt(stats.get('N50'))} bp",
            f"- 软掩蔽（小写碱基）：{_fmt(stats.get('softmasked_bp'))} bp（{100 * float(stats.get('softmasked_fraction') or 0):.2f}%）",
            f"- N 碱基：{_fmt(stats.get('N_bp'))} bp，GC：{100 * float(stats.get('GC_fraction') or 0):.2f}%",
            f"- 染色体级序列：{_fmt(stats.get('n_chromosomes'))} 条（{_fmt(stats.get('chromosome_bp'))} bp）",
            f"- 主 scaffold（无染色体命名时用于均衡选板）：{_fmt(stats.get('n_principal_scaffolds'))} 条",
            f"- 未锚定序列：{_fmt(stats.get('n_unplaced'))} 条（{_fmt(stats.get('unplaced_bp'))} bp）",
            f"- 注释：{g01.get('annotation_note', stats.get('annotation_note', '见 01_prepare'))}",
            "",
        ]
    else:
        lines += ["本报告未包含 01 阶段结果（可能是从已有引物表直接评分）。", ""]

    ssr = g02.get("statistics") or {}
    if ssr:
        lines += [
            "## 2. SSR 识别",
            "",
            f"- 总位点数：{_fmt(ssr.get('n_loci'))}（完全 SSR {_fmt(ssr.get('n_perfect'))}，复合 SSR {_fmt(ssr.get('n_compound'))}）",
            f"- 密度：{_fmt(ssr.get('density_per_mb'))} / Mb",
            f"- 基因区分布：{ssr.get('gene_region', {})}",
            f"- 完全 SSR 基序长度：{ssr.get('motif_classes_perfect', {})}",
            f"- 扫描器：{g02.get('scanner', 'built-in 或 MISA 导入')}",
            "",
        ]

    if g03:
        lines += [
            "## 3. 预筛与分层抽样",
            "",
            f"- 预筛通过：{_fmt(g03.get('prefilter_passed'))}",
            f"- 抽中位点数：{_fmt(g03.get('selected'))}（基因区 {_fmt(g03.get('genic_selected'))}，比例 {g03.get('genic_fraction', 0):.3f}）",
            f"- 过滤计数：{g03.get('filter_counts', {})}",
            "",
        ]

    if g04:
        lines += [
            "## 4. 引物设计（Primer3）",
            "",
            f"- 输入位点：{_fmt(g04.get('loci_input'))}，失败 {_fmt(g04.get('loci_failed'))}",
            f"- 设计成功引物对：{_fmt(g04.get('pairs_designed'))}（每位点最多返回 {g04.get('primer_num_return', '')} 对）",
            f"- 送特异性检查：{_fmt(g04.get('pairs_sent_to_specificity'))}",
            f"- 产物范围：{g04.get('product_range', '')} bp；ΔTm ≤ {g04.get('max_tm_diff', '')} °C；发夹/二聚体阈值 {g04.get('max_hairpin_th', '')} °C",
            "",
        ]

    if g05:
        lines += [
            "## 5. 全基因组特异性",
            "",
            f"- 方法：{g05.get('method', '')}",
            f"- 索引策略：{g05.get('grouping_strategy', '')}，组数 { _fmt(g05.get('n_groups')) }",
            f"- 检查引物对：{_fmt(g05.get('pairs'))}，通过 {_fmt(g05.get('passed'))}，未通过 {_fmt(g05.get('failed'))}",
            f"- 失败原因：{g05.get('failure_reasons', {})}",
            "",
        ]

    val = g06
    if val:
        spacing = val.get("min_spacing_bp")
        lines += [
            "## 6. 评分与选板",
            "",
            f"- 评分输入：{_fmt(val.get('n_input'))} 对，唯一位点通过 {_fmt(val.get('n_unique') or val.get('unique'))}",
            f"- 使用的最小间距：{_fmt(spacing)} bp（{'自动' if val.get('spacing_mode') == 'auto' else '配置指定'}）",
            f"- Tier 1 严格面板：{_fmt((val.get('tier1') or {}).get('n') or val.get('tier1_panel'))} 对",
            f"- Tier 2 平衡面板：{_fmt((val.get('tier2') or {}).get('n') or val.get('tier2_panel'))} 对",
            f"- 96 孔实验面板：{_fmt((val.get('panel96') or {}).get('n') or val.get('panel96'))} 对",
        ]
        if val.get("custom"):
            lines.append(f"- 自定义面板：{_fmt((val.get('custom') or {}).get('n'))} 对")
        issues = []
        for key in ("tier1", "tier2", "panel96", "custom"):
            block = val.get(key) or {}
            if block.get("issues"):
                issues.append(f"{key}: {block['issues']}")
        if val.get("ok") is False or issues:
            lines += ["", "注意：部分面板校验未完全通过："] + [f"- {x}" for x in issues]
        else:
            lines.append("- 校验：各实验面板无扩增子重叠，且满足最小间距要求。")
        lines.append("")
        lines += [
            "评分公式：`score = 100 - Σpenalty + gene_bonus`（基因区默认 +2），不再使用 5-mer 背景频率。",
            "罚分项包括：13-mer 种子命中（若有）、Tm 差与偏离 60 °C、GC、发夹、二聚体、3′ 端稳定性、引物低复杂度、产物长度、扩增子内额外 SSR、基序类型（二核苷酸 stutter 风险）和重复次数。",
            "",
        ]

    lines += [
        "## 7. 主要输出文件",
        "",
        "- `01_prepare/` 基因组统计、序列分类、基因/TE 区间、输入 SHA-256",
        "- `02_ssr/all_ssr_loci.tsv` 全部 SSR 位点目录",
        "- `03_sample/sampled_loci.tsv` 分层抽样后的设计位点",
        "- `04_design/designed_all_pairs.tsv` 全部设计成功的引物对",
        "- `05_specificity/specificity_audit.tsv` 特异性通过/失败原因",
        "- `06_panels/panel_tier1_strict.tsv`、`panel_tier2_balanced.tsv`、`panel_96well_ready.tsv`",
        "- `06_panels/validation.json` 可机读校验结果",
        "- `SUMMARY_REPORT.md` 本报告",
        "",
        "## 8. 湿实验建议（通用）",
        "",
        "1. 优先用 96 孔面板做第一轮 PCR，带空白对照；13-mer 种子命中偏高的位点务必加阴性对照。",
        "2. 在目标种质或群体中验证扩增与多态性，计算 PIC、Ho、He。",
        "3. 二核苷酸位点毛细管电泳可能出现 stutter，解释时谨慎。",
        "4. 本流程给出的是电子设计与全基因组电子 PCR 结果，不能替代湿实验确认。",
        "",
    ]
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path
