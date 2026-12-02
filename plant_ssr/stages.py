"""Pipeline stages 01–07. Each is idempotent: complete outputs are skipped unless force=True."""
from __future__ import annotations

import json
import logging
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Optional

from plant_ssr.config import primer3_global_args, resolved_min_spacing, stage_dir
from plant_ssr.genome import classify_sequences, placed_names, summarize_genome
from plant_ssr.io_utils import (
    complete_marker,
    ensure_fasta_store,
    load_gene_intervals,
    load_te_intervals,
    read_json,
    read_tsv,
    sha256_file,
    stage_is_complete,
    write_bed,
    write_complete,
    write_json,
    write_tsv,
)
from plant_ssr.primers import design_locus, extract_window, max_homopolymer, mer_diversity
from plant_ssr.report import write_summary_report
from plant_ssr.scoring import (
    greedy_spaced,
    infer_lengths,
    panel_spacing_stats,
    score_pair,
    select_96,
    sort_key,
)
from plant_ssr.specificity import (
    merge_group_counts,
    plan_index_groups,
    resolve_specificity_method,
    run_builtin_specificity,
    run_mfeprimer_group,
    which_tool,
    write_group_manifest,
    write_slurm_script,
)
from plant_ssr.ssr_scan import (
    annotate_loci,
    assign_ids,
    discover_misa_files,
    import_ssr_table,
    locus_to_row,
    parse_misa_file,
    scan_sequence,
    statistics as ssr_statistics,
)
from plant_ssr.io_utils import interval_overlaps

log = logging.getLogger("plant_ssr")


def _prepare_stage(cfg: dict, name: str) -> Path:
    folder = stage_dir(cfg, name)
    force = bool(cfg["project"].get("force"))
    if folder.exists() and stage_is_complete(folder) and not force:
        log.info("跳过已完成阶段 %s（%s）", name, complete_marker(folder))
        return folder
    if folder.exists() and not force and any(folder.iterdir()) and not stage_is_complete(folder):
        raise SystemExit(f"阶段目录已存在但不完整，拒绝覆盖：{folder}。请加 --force 或换输出目录。")
    if force and folder.exists() and not stage_is_complete(folder):
        # allow rewrite of incomplete dir
        pass
    if force and folder.exists() and stage_is_complete(folder):
        # rewrite
        pass
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def _skip(cfg: dict, name: str) -> Optional[Path]:
    folder = stage_dir(cfg, name)
    if stage_is_complete(folder) and not cfg["project"].get("force"):
        log.info("跳过已完成阶段 %s", name)
        return folder
    return None


# ---------------------------------------------------------------------------
# 01 prepare genome
# ---------------------------------------------------------------------------

def stage_prepare_genome(cfg: dict) -> dict:
    if (skipped := _skip(cfg, "01_prepare")):
        return read_json(complete_marker(skipped))
    fasta_path = Path(cfg["inputs"]["fasta"] or "")
    if not fasta_path.is_file():
        raise SystemExit(f"找不到基因组 FASTA：{fasta_path}")
    out = _prepare_stage(cfg, "01_prepare")
    store = ensure_fasta_store(fasta_path, out / (fasta_path.name + ".fai"))
    names = store.names
    lengths = store.lengths()
    if len(names) != len(set(names)):
        raise SystemExit("FASTA 中存在重复序列名")
    gcfg = cfg["genome"]
    categories = classify_sequences(
        names, lengths,
        chromosome_names=gcfg.get("chromosome_names"),
        chromosome_name_regex=gcfg.get("chromosome_name_regex"),
        unplaced_name_regex=gcfg.get("unplaced_name_regex"),
        min_chromosome_length=int(gcfg.get("min_chromosome_length") or 1_000_000),
    )
    summary = summarize_genome(store, names, lengths, categories)
    gene_intervals, gene_meta = {}, {"note": "未提供 GFF3/GTF，按无注释继续（gene_region=no_annotation）。"}
    gff = cfg["inputs"].get("gff")
    if gff:
        gff_path = Path(gff)
        if not gff_path.is_file():
            raise SystemExit(f"找不到注释文件：{gff_path}")
        gene_intervals, gene_meta = load_gene_intervals(
            gff_path, gcfg["gene_features"], gcfg["gene_feature_fallback"], lengths, bool(gcfg.get("strict_gff"))
        )
        write_bed(out / "gene_regions.bed", gene_intervals)
    te_intervals, te_meta = {}, {"note": "未提供 TE/重复注释。"}
    te = cfg["inputs"].get("te_annotation")
    if te:
        te_path = Path(te)
        if not te_path.is_file():
            raise SystemExit(f"找不到 TE 注释：{te_path}")
        te_intervals, te_meta = load_te_intervals(te_path, cfg["inputs"].get("te_annotation_format") or "auto", lengths)
        write_bed(out / "te_regions.bed", te_intervals)

    provenance = {
        "fasta": {"path": str(fasta_path), "sha256": sha256_file(fasta_path), "size": fasta_path.stat().st_size},
    }
    if gff:
        provenance["gff"] = {"path": str(gff), "sha256": sha256_file(Path(gff)), "size": Path(gff).stat().st_size}
    if te:
        provenance["te_annotation"] = {"path": str(te), "sha256": sha256_file(Path(te)), "size": Path(te).stat().st_size}

    write_tsv(out / "sequences.tsv", summary["rows"])
    stats = dict(summary["stats"])
    stats["annotation_note"] = gene_meta.get("note") or (
        f"使用特征 {gene_meta.get('features_used')}，区间 {gene_meta.get('n_intervals')}"
        + ("（回退到 mRNA/transcript/CDS）" if gene_meta.get("used_fallback_features") else "")
    )
    write_json(out / "genome_stats.json", stats)
    write_json(out / "classification.json", {"categories": categories, "placed_units": placed_names(categories)})
    write_json(out / "annotation_meta.json", {"gene": gene_meta, "te": te_meta})
    write_json(out / "provenance.json", provenance)
    payload = {
        "stage": "01_prepare",
        "stats": stats,
        "n_sequences": len(names),
        "categories_counts": {
            "chromosome": sum(c == "chromosome" for c in categories.values()),
            "principal_scaffold": sum(c == "principal_scaffold" for c in categories.values()),
            "unplaced": sum(c == "unplaced" for c in categories.values()),
        },
        "annotation_note": stats["annotation_note"],
        "provenance": provenance,
        "fasta": str(fasta_path),
        "index_sidecar": str(out / (fasta_path.name + ".fai")),
    }
    write_complete(out, payload)
    log.info("01_prepare 完成：%s 条序列，总长 %s bp", len(names), stats["total_bp"])
    return payload


def _load_prep(cfg: dict):
    folder = stage_dir(cfg, "01_prepare")
    if not stage_is_complete(folder):
        raise SystemExit("请先运行 01_prepare_genome")
    store = ensure_fasta_store(Path(cfg["inputs"]["fasta"]), folder / (Path(cfg["inputs"]["fasta"]).name + ".fai"))
    classification = read_json(folder / "classification.json")
    stats = read_json(folder / "genome_stats.json")
    gene = {}
    te = {}
    if (folder / "gene_regions.bed").is_file():
        from plant_ssr.io_utils import load_bed
        gene = load_bed(folder / "gene_regions.bed")
    if (folder / "te_regions.bed").is_file():
        from plant_ssr.io_utils import load_bed
        te = load_bed(folder / "te_regions.bed")
    return store, classification, stats, gene, te


# ---------------------------------------------------------------------------
# 02 find SSRs
# ---------------------------------------------------------------------------

def stage_find_ssrs(cfg: dict) -> dict:
    if (skipped := _skip(cfg, "02_ssr")):
        return read_json(complete_marker(skipped))
    store, classification, stats, gene, te = _load_prep(cfg)
    out = _prepare_stage(cfg, "02_ssr")
    scfg = cfg["ssr"]
    min_repeats = {int(k): int(v) for k, v in scfg["min_repeats"].items()}
    loci = []
    scanner = "built-in"
    if cfg["inputs"].get("existing_ssr_table"):
        scanner = "imported_table"
        loci = import_ssr_table(Path(cfg["inputs"]["existing_ssr_table"]))
        # fill chrom if the table used sequence names already
    elif cfg["inputs"].get("existing_misa"):
        scanner = "misa_import"
        for chrom, path in discover_misa_files(Path(cfg["inputs"]["existing_misa"])):
            for loc in parse_misa_file(path, chrom):
                loci.append(loc)
    else:
        for name in store.names:
            seq = store.fetch(name)
            for loc in scan_sequence(
                seq, min_repeats,
                max_motif_length=int(scfg["max_motif_length"]),
                compound_gap=int(scfg["compound_gap"]),
                exclude_mononucleotide=bool(scfg.get("exclude_mononucleotide", True)),
            ):
                loc["chrom"] = name
                loci.append(loc)
    loci = annotate_loci(loci, gene, te, fasta=store)
    loci = assign_ids(loci, cfg["project"].get("marker_prefix") or "SSR")
    rows = [locus_to_row(loc) for loc in loci]
    write_tsv(out / "all_ssr_loci.tsv", rows)
    summary = ssr_statistics(loci, store.lengths())
    write_json(out / "ssr_statistics.json", summary)
    payload = {"stage": "02_ssr", "scanner": scanner, "statistics": summary, "n_loci": len(loci)}
    write_complete(out, payload)
    log.info("02_ssr 完成：%s 个位点（%s）", len(loci), scanner)
    return payload


# ---------------------------------------------------------------------------
# 03 filter + sample
# ---------------------------------------------------------------------------

def stage_filter_and_sample(cfg: dict) -> dict:
    if (skipped := _skip(cfg, "03_sample")):
        return read_json(complete_marker(skipped))
    store, classification, stats, gene, te = _load_prep(cfg)
    ssr_dir = stage_dir(cfg, "02_ssr")
    if not (ssr_dir / "all_ssr_loci.tsv").is_file():
        raise SystemExit("请先运行 02_find_ssrs")
    out = _prepare_stage(cfg, "03_sample")
    loci = read_tsv(ssr_dir / "all_ssr_loci.tsv")
    # catalog of all SSR intervals for flank-other-SSR checks
    other = defaultdict(list)
    for row in loci:
        other[row["chrom"]].append((int(row["start_1based"]) - 1, int(row["end_1based"])))
    for chrom in other:
        other[chrom].sort()

    fcfg = cfg["filter"]
    scfg = cfg["sample"]
    flank = int(fcfg["flank_bp"])
    allowed_k = {int(x) for x in fcfg.get("allowed_motif_lengths") or [2, 3, 4, 5, 6]}
    min_reps = {int(k): int(v) for k, v in (fcfg.get("design_min_repeats") or {}).items()}
    lengths = store.lengths()
    filter_counts = defaultdict(int)
    passed = []
    for row in loci:
        filter_counts["input"] += 1
        typ = row.get("type") or ""
        if fcfg.get("require_perfect") and not typ.startswith("p"):
            filter_counts["not_perfect"] += 1
            continue
        k = int(row["motif_length"] or 0)
        reps = int(row["repeats"] or 0)
        if k not in allowed_k:
            filter_counts["motif_length"] += 1
            continue
        if k in min_reps and reps < min_reps[k]:
            filter_counts["below_min_repeats"] += 1
            continue
        start, end = int(row["start_1based"]), int(row["end_1based"])
        chrom = row["chrom"]
        if start <= flank or end + flank > lengths[chrom]:
            filter_counts["edge"] += 1
            continue
        template, offset, reason = extract_window(store, chrom, start, end, flank)
        if reason:
            filter_counts[reason] += 1
            continue
        up = template.upper()
        if fcfg.get("exclude_flank_N") and any(b not in "ACGT" for b in up):
            filter_counts["non_acgt"] += 1
            continue
        left, right = template[:flank], template[-flank:]
        soft_frac = (sum(ch in "acgt" for ch in left) + sum(ch in "acgt" for ch in right)) / max(1, 2 * flank)
        if fcfg.get("exclude_flank_softmask") and (any(ch in "acgt" for ch in left) or any(ch in "acgt" for ch in right)):
            filter_counts["flank_softmask"] += 1
            continue
        if soft_frac > float(fcfg.get("max_softmask_fraction_flank") or 1.0):
            filter_counts["flank_softmask_fraction"] += 1
            continue
        diversity = min(mer_diversity(up[:flank]), mer_diversity(up[-flank:]))
        homo = max(max_homopolymer(up[:flank]), max_homopolymer(up[-flank:]))
        if diversity < int(fcfg.get("min_flank_3mer_diversity") or 0):
            filter_counts["low_complexity_flank"] += 1
            continue
        if homo > int(fcfg.get("max_flank_homopolymer") or 10**9):
            filter_counts["low_complexity_flank"] += 1
            continue
        if fcfg.get("exclude_flank_te") and te:
            if interval_overlaps(te.get(chrom, []), start - 1 - flank, end + flank):
                filter_counts["flank_te"] += 1
                continue
        if fcfg.get("exclude_flank_other_ssr"):
            self_a, self_b = start - 1, end
            left_hit = interval_overlaps(
                [iv for iv in other.get(chrom, []) if iv != (self_a, self_b)],
                start - 1 - flank, start - 1,
            )
            right_hit = interval_overlaps(
                [iv for iv in other.get(chrom, []) if iv != (self_a, self_b)],
                end, end + flank,
            )
            if left_hit or right_hit:
                filter_counts["flank_other_ssr"] += 1
                continue
        rec = dict(row)
        rec["flank_min_3mer_diversity"] = diversity
        rec["flank_max_homopolymer"] = homo
        rec["flank_softmask_fraction"] = round(soft_frac, 4)
        passed.append(rec)
        filter_counts["passed_prefilter"] += 1

    categories = classification["categories"]
    prefer_k = {int(x) for x in scfg.get("prefer_motif_lengths") or [3, 4]}

    def rank_tuple(row):
        k = int(row["motif_length"])
        reps = int(row["repeats"])
        genic = row.get("gene_region") == "genic"
        motif_pref = 0 if k in prefer_k else 1
        genic_pref = 0 if genic else 1
        return (motif_pref, genic_pref, -reps, -int(row["flank_min_3mer_diversity"]), int(row["flank_max_homopolymer"]), row["ID"])

    boxes = defaultdict(list)
    bins_chr = int(scfg.get("bins_per_chromosome") or 100)
    bins_unp = int(scfg.get("bins_per_unplaced") or 1)
    max_per_bin = int(scfg.get("max_per_bin") or 8)
    target = int(scfg.get("target_loci") or 8000)
    for row in passed:
        chrom = row["chrom"]
        cat = categories.get(chrom, "unplaced")
        n_bins = bins_chr if cat in {"chromosome", "principal_scaffold"} else bins_unp
        n_bins = max(1, n_bins)
        index = min(n_bins - 1, (int(row["start_1based"]) - 1) * n_bins // lengths[chrom])
        boxes[chrom, index].append(row)

    selected = []
    for key in sorted(boxes):
        items_sorted = sorted(boxes[key], key=rank_tuple)
        selected.extend(items_sorted[:max_per_bin])
    if len(selected) > target:
        first, rest = [], []
        for key in sorted(boxes):
            items_sorted = sorted(boxes[key], key=rank_tuple)
            if items_sorted:
                first.append(items_sorted[0])
                rest.extend(items_sorted[1:max_per_bin])
        rest = sorted(rest, key=rank_tuple)
        selected = first + rest[:max(0, target - len(first))]

    genic_n = sum(r.get("gene_region") == "genic" for r in selected)
    summary = {
        "filter_counts": dict(filter_counts),
        "prefilter_passed": len(passed),
        "selected": len(selected),
        "genic_selected": genic_n,
        "genic_fraction": (genic_n / len(selected)) if selected else 0,
        "genic_target_fraction": scfg.get("genic_target_fraction"),
        "motif_length": {str(k): sum(int(r["motif_length"]) == k for r in selected) for k in sorted({int(r["motif_length"]) for r in selected} or [2, 3, 4])},
    }
    write_tsv(out / "prefilter_passed.tsv", passed)
    write_tsv(out / "sampled_loci.tsv", selected)
    write_json(out / "sample_summary.json", summary)
    payload = {"stage": "03_sample", **summary}
    write_complete(out, payload)
    log.info("03_sample 完成：预筛 %s，抽中 %s", len(passed), len(selected))
    return payload


# ---------------------------------------------------------------------------
# 04 design
# ---------------------------------------------------------------------------

def _design_one(args):
    row, fasta, cfg = args
    from plant_ssr.io_utils import ensure_fasta_store
    from plant_ssr.primers import design_locus, extract_window
    store = ensure_fasta_store(Path(fasta), Path(cfg["_fai_sidecar"]))
    flank = int(cfg["filter"]["flank_bp"])
    template, offset, reason = extract_window(store, row["chrom"], int(row["start_1based"]), int(row["end_1based"]), flank)
    if reason:
        return [], {"ID": row["ID"], "left_explain": "", "right_explain": "", "pair_explain": reason}
    return design_locus(row, template, offset, cfg)


def stage_design_primers(cfg: dict) -> dict:
    if (skipped := _skip(cfg, "04_design")):
        return read_json(complete_marker(skipped))
    sample = stage_dir(cfg, "03_sample") / "sampled_loci.tsv"
    if not sample.is_file():
        raise SystemExit("请先运行 03_filter_and_sample")
    store, classification, stats, gene, te = _load_prep(cfg)
    out = _prepare_stage(cfg, "04_design")
    loci = read_tsv(sample)
    write_json(out / "primer3_parameters.json", primer3_global_args(cfg))
    cfg = dict(cfg)
    cfg["_fai_sidecar"] = str(stage_dir(cfg, "01_prepare") / (Path(cfg["inputs"]["fasta"]).name + ".fai"))
    success, failed = [], []
    threads = int(cfg["project"].get("threads") or 1)
    fasta = cfg["inputs"]["fasta"]
    if threads > 1 and len(loci) > 1:
        with ProcessPoolExecutor(max_workers=threads) as pool:
            for i, (pairs, fail) in enumerate(pool.map(_design_one, [(r, fasta, cfg) for r in loci], chunksize=5), 1):
                if fail and not pairs:
                    failed.append(fail)
                else:
                    success.extend(pairs)
                if i % 200 == 0:
                    log.info("DESIGN_PROGRESS %s loci, pairs %s", i, len(success))
    else:
        for i, row in enumerate(loci, 1):
            pairs, fail = _design_one((row, fasta, cfg))
            if fail and not pairs:
                failed.append(fail)
            else:
                success.extend(pairs)
            if i % 200 == 0:
                log.info("DESIGN_PROGRESS %s loci, pairs %s", i, len(success))
    if not success:
        write_tsv(out / "design_failed.tsv", failed)
        raise SystemExit("没有设计成功的引物，请检查位点侧翼或 Primer3 参数")
    max_send = int(cfg["primers"].get("max_pairs_per_locus_for_specificity") or 2)
    by_locus = defaultdict(list)
    for rec in success:
        by_locus[rec["ID"]].append(rec)
    mfe_rows = []
    sent = set()
    for loc_id, recs in by_locus.items():
        for rec in recs[:max_send]:
            rec["sent_to_specificity"] = 1
            mfe_rows.append(rec)
            sent.add(rec["pair_ID"])
    for rec in success:
        rec["sent_to_specificity"] = int(rec["pair_ID"] in sent)
    write_tsv(out / "designed_all_pairs.tsv", success)
    write_tsv(out / "designed_for_specificity.tsv", mfe_rows)
    write_tsv(out / "design_failed.tsv", failed, ["ID", "left_explain", "right_explain", "pair_explain"])
    with (out / "specificity_pairs.tsv").open("w", encoding="utf-8") as handle:
        for rec in mfe_rows:
            handle.write("\t".join([rec["pair_ID"], rec["forward_5to3"], rec["reverse_5to3"]]) + "\n")
    p = cfg["primers"]
    summary = dict(
        loci_input=len(loci),
        loci_failed=len(failed),
        pairs_designed=len(success),
        pairs_sent_to_specificity=len(mfe_rows),
        primer_num_return=p["num_return"],
        product_range=f"{p['product_min']}-{p['product_max']}",
        max_tm_diff=p["tm_diff_max"],
        max_hairpin_th=p["max_hairpin_th"],
    )
    write_json(out / "design_summary.json", summary)
    payload = {"stage": "04_design", **summary}
    write_complete(out, payload)
    log.info("04_design 完成：成功 %s 对，送检 %s 对", len(success), len(mfe_rows))
    return payload


# ---------------------------------------------------------------------------
# 05 specificity
# ---------------------------------------------------------------------------

def stage_check_specificity(cfg: dict) -> dict:
    if (skipped := _skip(cfg, "05_specificity")):
        return read_json(complete_marker(skipped))
    design_dir = stage_dir(cfg, "04_design")
    designed_path = design_dir / "designed_for_specificity.tsv"
    if not designed_path.is_file():
        raise SystemExit("请先运行 04_design_primers")
    store, classification, stats, gene, te = _load_prep(cfg)
    out = _prepare_stage(cfg, "05_specificity")
    designed = read_tsv(designed_path)
    groups = plan_index_groups(
        store.lengths(),
        small_genome_threshold_bp=int(cfg["specificity"]["small_genome_threshold_bp"]),
        max_group_bp=int(cfg["specificity"]["max_group_bp"]),
        sequence_order=store.names,
    )
    write_group_manifest(out / "group_manifest.tsv", groups)
    write_json(out / "group_plan.json", groups)
    method = resolve_specificity_method(cfg)
    log.info("特异性方法：%s；分组 %s 个（策略 %s）", method, len(groups), groups[0].get("strategy") if groups else "")

    if method == "skip":
        # Copy designed pairs through with empty specificity flags so scoring can still run.
        for rec in designed:
            rec.setdefault("ID", rec.get("pair_ID"))
            rec["unique_loci"] = ""
            rec["exact_target"] = ""
            rec["forward_seed_hits"] = rec.get("forward_seed_hits") or 0
            rec["reverse_seed_hits"] = rec.get("reverse_seed_hits") or 0
            rec["specificity"] = "SKIPPED"
            rec["failure_reason"] = "specificity_skipped"
        write_tsv(out / "specificity_audit.tsv", designed)
        payload = {"stage": "05_specificity", "method": "skip", "pairs": len(designed), "passed": 0, "failed": 0, "n_groups": len(groups), "grouping_strategy": groups[0]["strategy"] if groups else ""}
        write_complete(out, payload)
        return payload

    if method == "builtin":
        merged = run_builtin_specificity(store, designed, cfg)
    elif method == "mfeprimer":
        exe = which_tool(cfg["specificity"].get("mfeprimer_exe") or "mfeprimer")
        if not exe:
            raise SystemExit("未找到 MFEprimer 可执行文件。请在配置 specificity.mfeprimer_exe 中指定路径，或改用 builtin / auto。")
        if cfg["slurm"].get("enabled") or cfg["specificity"].get("submit_slurm"):
            slurm_path = out / "run_mfe_array.sbatch"
            write_slurm_script(slurm_path, cfg, len(groups), Path.cwd(), Path(__file__).resolve().parents[1] / "scripts" / "05_check_specificity.py")
            write_json(out / "slurm_pending.json", {"n_groups": len(groups), "sbatch": str(slurm_path), "note": "已生成 Slurm 数组脚本，尚未提交。提交后等全部组完成后重新运行本阶段（或运行 --merge-only）。"})
            payload = {
                "stage": "05_specificity", "method": "mfeprimer_slurm_pending",
                "pairs": len(designed), "passed": 0, "failed": 0,
                "n_groups": len(groups), "grouping_strategy": groups[0]["strategy"],
                "sbatch": str(slurm_path),
            }
            # Do not write _COMPLETE so a later merge can finish the stage.
            write_json(out / "pending.json", payload)
            log.info("已写 Slurm 脚本 %s（%s 组）。提交并全部完成后请再运行本阶段。", slurm_path, len(groups))
            return payload
        group_dirs = []
        for group in groups:
            gdir = out / "groups" / group["group_id"]
            run_mfeprimer_group(
                mfe=exe, fasta_store=store, group=group,
                pairs_tsv=design_dir / "specificity_pairs.tsv",
                designed={r["pair_ID"]: r for r in designed},
                out_dir=gdir, cfg=cfg,
            )
            group_dirs.append(gdir)
        merged = merge_group_counts(group_dirs, designed)
    else:
        raise SystemExit(f"不支持的特异性方法：{method}")

    write_tsv(out / "specificity_audit.tsv", merged)
    passed = [r for r in merged if r.get("specificity") == "PASS"]
    write_tsv(out / "final_specific_primers.tsv", passed)
    reasons = defaultdict(int)
    for r in merged:
        reasons[r.get("failure_reason") or ""] += 1
    payload = {
        "stage": "05_specificity",
        "method": method,
        "pairs": len(merged),
        "passed": len(passed),
        "failed": len(merged) - len(passed),
        "failure_reasons": dict(reasons),
        "n_groups": len(groups),
        "grouping_strategy": groups[0]["strategy"] if groups else "",
    }
    write_json(out / "specificity_summary.json", payload)
    write_complete(out, payload)
    log.info("05_specificity 完成：通过 %s / %s（%s）", len(passed), len(merged), method)
    return payload


# ---------------------------------------------------------------------------
# 06 score + select
# ---------------------------------------------------------------------------

def _unique_ok(row: dict, require: bool) -> bool:
    if not require:
        return True
    if row.get("specificity") in {"SKIPPED", ""} and row.get("unique_loci") in ("", None):
        return True
    try:
        return int(row.get("unique_loci") or 0) == 1 and int(row.get("exact_target") or 0) == 1
    except (TypeError, ValueError):
        return False


def stage_score_and_select(cfg: dict, primers_path: Optional[Path] = None, output_dir: Optional[Path] = None) -> dict:
    """Score primers and emit panels. Can run standalone on an existing TSV."""
    if output_dir is not None:
        # isolated output (tests / standalone)
        cfg = dict(cfg)
        cfg["project"] = dict(cfg["project"])
        cfg["project"]["output_dir"] = str(output_dir)
        # still use 06_panels under output_dir
    dest_parent = Path(cfg["project"]["output_dir"])
    # If already complete and not force, skip — unless standalone primers_path + custom output
    folder_name = "06_panels"
    if primers_path is None and output_dir is None and (skipped := _skip(cfg, folder_name)):
        return read_json(skipped / "validation.json") if (skipped / "validation.json").is_file() else read_json(complete_marker(skipped))

    out = dest_parent / folder_name
    if out.exists() and stage_is_complete(out) and not cfg["project"].get("force"):
        log.info("跳过已完成阶段 06_panels")
        return read_json(out / "validation.json")
    out.mkdir(parents=True, exist_ok=True)

    if primers_path is None:
        # prefer unique specific primers; fall back to designed_all
        cand = [
            stage_dir(cfg, "05_specificity") / "final_specific_primers.tsv",
            stage_dir(cfg, "05_specificity") / "specificity_audit.tsv",
            stage_dir(cfg, "04_design") / "designed_for_specificity.tsv",
            stage_dir(cfg, "04_design") / "designed_all_pairs.tsv",
        ]
        primers_path = next((p for p in cand if p.is_file()), None)
        if primers_path is None:
            raise SystemExit("找不到可评分的引物表。请先运行上游阶段，或使用 --primers。")
    rows = read_tsv(Path(primers_path))
    if not rows:
        raise SystemExit(f"引物表为空：{primers_path}")
    for row in rows:
        row.setdefault("ID", row.get("pair_ID") or row.get("ID"))
        if not row.get("predicted_amplicon_5to3"):
            raise SystemExit(f"{row.get('ID')} 缺少 predicted_amplicon_5to3，无法评分")

    # placed units
    placed = None
    lengths_explicit = None
    class_path = stage_dir(cfg, "01_prepare") / "classification.json"
    stats_path = stage_dir(cfg, "01_prepare") / "genome_stats.json"
    genome_bp = None
    median_seq = None
    if class_path.is_file():
        classification = read_json(class_path)
        placed = classification.get("placed_units") or placed_names(classification.get("categories") or {})
    if stats_path.is_file():
        stats = read_json(stats_path)
        genome_bp = stats.get("total_bp")
    if placed is None:
        # infer from the table: treat every chrom as a placed unit unless name looks unplaced
        import re
        unp = re.compile(cfg["genome"]["unplaced_name_regex"])
        chroms = []
        seen = set()
        for r in rows:
            c = r["chrom"]
            if c not in seen:
                seen.add(c)
                if not unp.search(c):
                    chroms.append(c)
        placed = chroms or sorted(seen)
    placed_set = set(placed)
    if not cfg["score"].get("include_unplaced_in_panel", False):
        pass

    lengths = infer_lengths(rows, lengths_explicit)
    min_spacing = resolved_min_spacing(cfg, genome_bp, median_seq)
    # If auto and we only have inferred ends (standalone table), still honor numeric config;
    # for a large-chrom table like Ophiopogon top500, inferred max coords are hundreds of Mb
    # so auto would still be 2 Mb if genome_bp is unknown... Use max inferred length * n as proxy.
    if cfg["score"]["min_spacing_bp"] in (None, "", "auto") and genome_bp is None:
        proxy = sum(lengths.values())
        min_spacing = resolved_min_spacing(cfg, proxy, None)

    require_unique = bool(cfg["score"].get("require_unique_locus", True))
    scored = []
    unique = []
    for row in rows:
        metrics = score_pair(row, cfg, placed_set)
        item = dict(row)
        item.update(metrics)
        scored.append(item)
        if _unique_ok(item, require_unique) and (not require_unique or item.get("specificity") in ("PASS", "SKIPPED", "", None) or int(item.get("unique_loci") or 0) == 1):
            if not require_unique or int(item.get("unique_loci") or 1) == 1:
                unique.append(item)
    # If require_unique but this is a pre-filtered unique table (all unique_loci=1), unique == all
    if require_unique:
        unique = [r for r in scored if int(r.get("unique_loci") or 0) == 1 and int(r.get("exact_target") or 0) == 1]
        # allow tables that already passed uniqueness but used blank exact_target? no, be strict
        if not unique and all((r.get("unique_loci") in ("", None)) for r in scored):
            unique = list(scored)
    unique.sort(key=sort_key)
    for i, row in enumerate(unique, 1):
        row["rank"] = i

    if not cfg["score"].get("include_unplaced_in_panel", False):
        pool_base = [r for r in unique if r["chrom"] in placed_set]
    else:
        pool_base = list(unique)

    tier1_pool = [r for r in pool_base if int(r.get("pass_tier1_quality") or 0) == 1]
    practical = [r for r in pool_base if int(r.get("pass_practical_quality") or 0) == 1]
    if not practical:
        practical = list(pool_base)

    tier2_limit = int(cfg["score"].get("tier2_limit") or 200)
    panel96_n = int(cfg["score"].get("panel_96") or 96)
    custom_n = cfg["score"].get("custom_panel_size")

    tier1 = greedy_spaced(tier1_pool, min_spacing, first_cover=True)
    tier2 = greedy_spaced(practical, min_spacing, limit=tier2_limit, first_cover=True)
    panel96, meta96 = select_96(practical, placed, lengths, min_spacing, target=panel96_n)
    custom = []
    if custom_n:
        custom = greedy_spaced(practical, min_spacing, limit=int(custom_n), first_cover=True)

    def issues_for(name, rows_, expect_all=False):
        issues = []
        stats_ = panel_spacing_stats(rows_, placed)
        if stats_["overlapping_amplicon_pairs"]:
            issues.append(f"重叠扩增子 {stats_['overlapping_amplicon_pairs']} 对")
        if stats_["closest"] and stats_["closest"][0] < min_spacing:
            issues.append(f"最小间距 {stats_['closest'][0]} < {min_spacing}")
        if expect_all and stats_["missing_units"]:
            issues.append("缺少： " + ",".join(stats_["missing_units"]))
        ids = [r["ID"] for r in rows_]
        if len(ids) != len(set(ids)):
            issues.append("重复 ID")
        return {"panel": name, "ok": not issues, "issues": issues, "n": len(rows_), "spacing": stats_}

    v_tier1 = issues_for("tier1", tier1, expect_all=False)
    v_tier2 = issues_for("tier2", tier2, expect_all=True)
    v_96 = issues_for("panel96", panel96, expect_all=True)
    v_custom = issues_for("custom", custom, expect_all=False) if custom else None

    write_tsv(out / "all_scored.tsv", scored)
    write_tsv(out / "unique_scored.tsv", unique)
    write_tsv(out / "panel_tier1_strict.tsv", tier1)
    write_tsv(out / "panel_tier2_balanced.tsv", tier2)
    fields96 = [
        "well", "ID", "chrom", "start_1based", "motif", "repeats", "gene_region",
        "forward_5to3", "reverse_5to3", "re_forward_Tm", "re_reverse_Tm",
        "product_bp", "score", "canonical_motif", "motif_length", "tm_diff",
        "max_hairpin_Tm", "rank", "unique_loci", "exact_target",
    ]
    write_tsv(out / "panel_96well_ready.tsv", panel96, fields96)
    if custom:
        write_tsv(out / "panel_custom.tsv", custom)

    validation = {
        "ok": v_tier1["ok"] and v_tier2["ok"] and v_96["ok"] and (v_custom["ok"] if v_custom else True),
        "n_input": len(scored),
        "n_unique": len(unique),
        "n_tier1_pool": len(tier1_pool),
        "n_practical_pool": len(practical),
        "min_spacing_bp": min_spacing,
        "spacing_mode": "auto" if cfg["score"]["min_spacing_bp"] in (None, "", "auto") else "config",
        "placed_units": placed,
        "source_primers": str(primers_path),
        "tier1": v_tier1,
        "tier2": v_tier2,
        "panel96": {**v_96, "meta": meta96},
        "custom": v_custom,
        "scoring": "100 - sum(penalties) + gene_bonus; no 5-mer term",
    }
    write_json(out / "validation.json", validation)
    write_complete(out, {"stage": "06_panels", **{k: validation[k] for k in ("ok", "n_input", "n_unique", "min_spacing_bp")}})
    log.info("06_panels 完成：unique=%s tier1=%s tier2=%s panel96=%s", len(unique), len(tier1), len(tier2), len(panel96))
    return validation


# ---------------------------------------------------------------------------
# 07 report
# ---------------------------------------------------------------------------

def stage_report(cfg: dict, output_dir: Optional[Path] = None) -> dict:
    if output_dir is not None:
        cfg = dict(cfg)
        cfg["project"] = dict(cfg["project"])
        cfg["project"]["output_dir"] = str(output_dir)
    out = Path(cfg["project"]["output_dir"])
    report_path = out / "SUMMARY_REPORT.md"
    path = write_summary_report(cfg, report_path)
    # also copy under 07_report
    folder = out / "07_report"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "SUMMARY_REPORT.md").write_text(path.read_text(encoding="utf-8"), encoding="utf-8")
    write_complete(folder, {"stage": "07_report", "report": str(path)})
    log.info("07_report 完成：%s", path)
    return {"report": str(path)}


STAGE_FUNCS = {
    "01": stage_prepare_genome,
    "02": stage_find_ssrs,
    "03": stage_filter_and_sample,
    "04": stage_design_primers,
    "05": stage_check_specificity,
    "06": stage_score_and_select,
    "07": stage_report,
}
