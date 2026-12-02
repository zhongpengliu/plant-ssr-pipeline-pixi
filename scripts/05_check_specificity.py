#!/usr/bin/env python3
"""Stage 05: 全基因组特异性检查"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from plant_ssr.config import load_config
from plant_ssr.io_utils import setup_logging
from plant_ssr.stages import stage_check_specificity


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="全基因组特异性检查")
    parser.add_argument("--config", required=True)
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--output", help="覆盖 output_dir")

    args = parser.parse_args(argv)
    overrides = {"project": {}}
    if args.force:
        overrides["project"]["force"] = True
    if args.output:
        overrides["project"]["output_dir"] = args.output
    cfg = load_config(Path(args.config), overrides)
    Path(cfg["project"]["output_dir"]).mkdir(parents=True, exist_ok=True)
    setup_logging(Path(cfg["project"]["log_file"]))
    stage_check_specificity(cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
