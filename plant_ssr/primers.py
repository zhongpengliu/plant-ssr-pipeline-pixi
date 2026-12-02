"""Primer3 multi-candidate design and thermodynamic QC (plant-tuned defaults)."""
from __future__ import annotations

from typing import Optional

from plant_ssr.config import primer3_global_args, thermo_kwargs
from plant_ssr.ssr_scan import scan_perfect_ssrs, revcomp


def require_primer3():
    try:
        import primer3  # noqa: F401
        return primer3
    except ImportError as exc:
        raise SystemExit(
            "未安装 primer3-py。请在当前环境执行：pip install primer3-py\n"
            "本流程的引物设计与热力学评分都依赖它。"
        ) from exc


def max_homopolymer(seq: str) -> int:
    if not seq:
        return 0
    best = run = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            run += 1
            best = max(best, run)
        else:
            run = 1
    return best


def mer_diversity(seq: str, k: int = 3) -> int:
    if len(seq) < k:
        return 0
    return len({seq[i:i + k] for i in range(len(seq) - k + 1)})


def terminal_gc_run(seq: str) -> int:
    n = 0
    for base in reversed(seq):
        if base not in "GC":
            break
        n += 1
    return n


def terminal_at_run(seq: str) -> int:
    n = 0
    for base in reversed(seq):
        if base not in "AT":
            break
        n += 1
    return n


def extra_ssrs_in_window(seq_upper: str, target_start0: int, target_end0: int, min_repeats: Optional[dict] = None) -> list[dict]:
    min_repeats = min_repeats or {2: 6, 3: 5, 4: 5, 5: 5, 6: 5}
    extra = []
    for hit in scan_perfect_ssrs(seq_upper, min_repeats, exclude_mononucleotide=True):
        if hit["end0"] <= target_start0 or hit["start0"] >= target_end0:
            extra.append(hit)
        elif hit["start0"] < target_start0 or hit["end0"] > target_end0:
            if not (hit["start0"] == target_start0 and hit["end0"] == target_end0):
                extra.append(hit)
    return extra


def design_locus(row: dict, template: str, template_offset0: int, cfg: dict) -> tuple[list[dict], Optional[dict]]:
    """Design up to N primer pairs for one locus.

    *template* is the extracted window in original case (for lowercase masking).
    *template_offset0* is the 0-based genome coordinate of template[0].
    The SSR occupies template[flank : flank + ssr_len] if the window was built
    as flank + SSR + flank.
    """
    primer3 = require_primer3()
    p = cfg["primers"]
    flank = int(cfg["filter"]["flank_bp"])
    start = int(row["start_1based"])
    end = int(row["end_1based"])
    ssr_len = end - start + 1
    # Verify the SSR sits where we expect when the caller used flank-window extraction.
    target_pos = start - 1 - template_offset0
    if target_pos < 0 or target_pos + ssr_len > len(template):
        return [], {"ID": row["ID"], "left_explain": "", "right_explain": "", "pair_explain": "SSR 不在模板窗口内"}
    seq_args = {
        "SEQUENCE_ID": str(row["ID"]),
        "SEQUENCE_TEMPLATE": template,
        "SEQUENCE_TARGET": [target_pos, ssr_len],
    }
    result = primer3.bindings.design_primers(seq_args, primer3_global_args(cfg))
    n = int(result.get("PRIMER_PAIR_NUM_RETURNED") or 0)
    if n == 0:
        return [], {
            "ID": row["ID"],
            "left_explain": result.get("PRIMER_LEFT_EXPLAIN", ""),
            "right_explain": result.get("PRIMER_RIGHT_EXPLAIN", ""),
            "pair_explain": result.get("PRIMER_PAIR_EXPLAIN", ""),
        }
    thermo = thermo_kwargs(cfg)
    up = template.upper()
    pairs = []
    for j in range(min(n, int(p["num_return"]))):
        left, ll = result[f"PRIMER_LEFT_{j}"]
        right, rl = result[f"PRIMER_RIGHT_{j}"]
        fwd = result[f"PRIMER_LEFT_{j}_SEQUENCE"]
        rev = result[f"PRIMER_RIGHT_{j}_SEQUENCE"]
        product = int(result[f"PRIMER_PAIR_{j}_PRODUCT_SIZE"])
        if up[left:left + ll] != fwd or up[right - rl + 1:right + 1] != revcomp(rev):
            raise RuntimeError(f"Primer3 坐标与序列不一致：{row['ID']} pair {j}")
        # Primers must not include lowercase (soft-masked) template bases.
        raw_fwd = template[left:left + ll]
        raw_rev_bind = template[right - rl + 1:right + 1]
        if p.get("lowercase_masking") and (any(ch in "acgt" for ch in raw_fwd) or any(ch in "acgt" for ch in raw_rev_bind)):
            continue
        if p.get("require_3prime_gc") and (fwd[-1] not in "GC" or rev[-1] not in "GC"):
            continue
        tm_f = float(result[f"PRIMER_LEFT_{j}_TM"])
        tm_r = float(result[f"PRIMER_RIGHT_{j}_TM"])
        if abs(tm_f - tm_r) - 1e-12 > float(p["tm_diff_max"]):
            continue
        hair_f = primer3.calc_hairpin(fwd, **thermo)
        hair_r = primer3.calc_hairpin(rev, **thermo)
        homo_f = primer3.calc_homodimer(fwd, **thermo)
        homo_r = primer3.calc_homodimer(rev, **thermo)
        hetero = primer3.calc_heterodimer(fwd, rev, **thermo)
        max_hair = max(hair_f.tm if hair_f.structure_found else 0.0, hair_r.tm if hair_r.structure_found else 0.0)
        max_dimer = max(homo_f.tm, homo_r.tm, hetero.tm)
        if max_hair - 1e-12 > float(p["max_hairpin_th"]):
            continue
        if max_dimer - 1e-12 > float(p["max_dimer_th"]):
            continue
        amplicon = up[left:right + 1]
        extra = extra_ssrs_in_window(amplicon, (start - 1 - template_offset0) - left, (end - template_offset0) - left)
        rec = dict(row)
        rec.update({
            "pair_index": j,
            "pair_ID": f"{row['ID']}_P{j}",
            "forward_5to3": fwd,
            "reverse_5to3": rev,
            "forward_Tm": tm_f,
            "reverse_Tm": tm_r,
            "tm_diff": abs(tm_f - tm_r),
            "forward_GC_percent": result[f"PRIMER_LEFT_{j}_GC_PERCENT"],
            "reverse_GC_percent": result[f"PRIMER_RIGHT_{j}_GC_PERCENT"],
            "product_bp": product,
            "amplicon_start_1based": template_offset0 + left + 1,
            "amplicon_end_1based": template_offset0 + right + 1,
            "forward_end_1based": template_offset0 + left + ll,
            "reverse_start_1based": template_offset0 + right - rl + 2,
            "pair_penalty": result[f"PRIMER_PAIR_{j}_PENALTY"],
            "predicted_amplicon_5to3": amplicon,
            "local_hairpin_max_Tm": max_hair,
            "local_dimer_max_Tm": max_dimer,
            "extra_ssr_in_amplicon": len(extra),
        })
        rec["_local_key"] = (
            abs(tm_f - tm_r),
            max_hair,
            max(0.0, max_dimer - 30.0),
            abs(product - 200),
            len(extra),
            j,
        )
        pairs.append(rec)
    if not pairs:
        return [], {
            "ID": row["ID"],
            "left_explain": result.get("PRIMER_LEFT_EXPLAIN", ""),
            "right_explain": result.get("PRIMER_RIGHT_EXPLAIN", ""),
            "pair_explain": "Primer3 返回了候选，但均未通过本地质控（Tm 差/发夹/二聚体/软掩蔽/3′）",
        }
    pairs.sort(key=lambda r: r["_local_key"])
    for rec in pairs:
        rec.pop("_local_key", None)
    return pairs, None


def extract_window(fasta, chrom: str, start_1based: int, end_1based: int, flank_bp: int) -> tuple[str, int, str]:
    """Return (template_original_case, offset0, reason_if_invalid)."""
    length = fasta.length(chrom)
    start0 = start_1based - 1
    end0 = end_1based
    left = start0 - flank_bp
    right = end0 + flank_bp
    if left < 0 or right > length:
        return "", left, "edge"
    template = fasta.fetch(chrom, left, right)
    return template, left, ""
