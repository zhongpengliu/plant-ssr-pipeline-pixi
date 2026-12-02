#!/usr/bin/env python3
"""End-to-end CLI for the general plant genome-wide SSR pipeline."""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from plant_ssr.config import load_config  # noqa: E402
from plant_ssr.io_utils import setup_logging  # noqa: E402
from plant_ssr.stages import STAGE_FUNCS, stage_score_and_select, stage_report  # noqa: E402


def parse_stages(text: str) -> list[str]:
    if text.strip().lower() in {"all", ""}:
        return ["01", "02", "03", "04", "05", "06", "07"]
    parts = []
    for item in text.split(","):
        item = item.strip()
        if not item:
            continue
        key = item.split("_")[0]
        if key not in STAGE_FUNCS:
            raise SystemExit(f"未知阶段：{item}（可用 01–07 或 all）")
        parts.append(key)
    return parts


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="植物全基因组 SSR 标记开发通用流程")
    parser.add_argument("--config", required=True, help="JSON 配置文件路径")
    parser.add_argument("--stages", default="all", help="要运行的阶段，逗号分隔，或 all")
    parser.add_argument("--force", action="store_true", help="强制重跑已完成阶段")
    parser.add_argument("--output", help="覆盖配置中的 output_dir")
    parser.add_argument("--primers", help="直接对已有引物 TSV 运行 06/07（只读该表）")
    parser.add_argument("--threads", type=int, help="覆盖线程数")
    parser.add_argument("--fasta", help="覆盖基因组 FASTA")
    parser.add_argument("--gff", help="覆盖 GFF3/GTF，空字符串表示不用注释")
    args = parser.parse_args(argv)

    overrides = {"project": {}}
    if args.force:
        overrides["project"]["force"] = True
    if args.output:
        overrides["project"]["output_dir"] = args.output
    if args.threads:
        overrides["project"]["threads"] = args.threads
    if args.fasta or args.gff is not None:
        overrides["inputs"] = {}
        if args.fasta:
            overrides["inputs"]["fasta"] = args.fasta
        if args.gff is not None:
            overrides["inputs"]["gff"] = args.gff or None
    cfg = load_config(Path(args.config), overrides)
    Path(cfg["project"]["output_dir"]).mkdir(parents=True, exist_ok=True)
    setup_logging(Path(cfg["project"]["log_file"]))
    log = logging.getLogger("plant_ssr")
    log.info("配置：%s", cfg.get("_config_path"))
    log.info("输出：%s", cfg["project"]["output_dir"])

    stages = parse_stages(args.stages)
    primers = Path(args.primers) if args.primers else None
    if primers and not set(stages) <= {"06", "07"}:
        # If primers are given, default to 06+07 unless user already chose those
        if args.stages == "all":
            stages = ["06", "07"]

    for key in stages:
        log.info("==== 开始阶段 %s ====", key)
        if key == "06":
            stage_score_and_select(cfg, primers_path=primers)
        elif key == "07":
            stage_report(cfg)
        else:
            STAGE_FUNCS[key](cfg)
    log.info("全部请求阶段已结束")
    return 0


if __name__ == "__main__":
    sys.exit(main())
