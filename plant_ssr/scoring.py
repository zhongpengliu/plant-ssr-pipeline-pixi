"""Transparent multi-metric scoring and spaced, balanced panel selection."""
from __future__ import annotations

import math
from collections import Counter, defaultdict
from typing import Optional

from plant_ssr.config import thermo_kwargs, tm_kwargs
from plant_ssr.primers import max_homopolymer, require_primer3, terminal_at_run, terminal_gc_run
from plant_ssr.ssr_scan import revcomp, scan_perfect_ssrs


def gc_percent(seq: str) -> float:
    if not seq:
        return float("nan")
    return 100.0 * sum(b in "GC" for b in seq.upper()) / len(seq)


def max_dinucleotide_units(seq: str) -> int:
    best = 0
    seq = seq.upper()
    n = len(seq)
    for i in range(n - 1):
        motif = seq[i:i + 2]
        if motif[0] == motif[1]:
            continue
        units = 1
        j = i + 2
        while j + 2 <= n and seq[j:j + 2] == motif:
            units += 1
            j += 2
        if units > best:
            best = units
    return best


def amplicon_overlap(a, b) -> bool:
    if a["chrom"] != b["chrom"]:
        return False
    return not (
        int(a["amplicon_end_1based"]) < int(b["amplicon_start_1based"])
        or int(b["amplicon_end_1based"]) < int(a["amplicon_start_1based"])
    )


def spacing_bp(a, b) -> int:
    return abs(int(a["start_1based"]) - int(b["start_1based"]))


def _num(row: dict, key: str, default=0):
    val = row.get(key, "")
    if val in (None, ""):
        return default
    return val


def score_pair(row: dict, cfg: dict, placed: Optional[set] = None) -> dict:
    """Score one primer pair. Does not use 5-mer background counts."""
    primer3 = require_primer3()
    thermo = thermo_kwargs(cfg)
    tmk = tm_kwargs(cfg)
    fwd, rev = row["forward_5to3"], row["reverse_5to3"]
    amp = row["predicted_amplicon_5to3"]
    out = {}
    hair_f = primer3.calc_hairpin(fwd, **thermo)
    hair_r = primer3.calc_hairpin(rev, **thermo)
    homo_f = primer3.calc_homodimer(fwd, **thermo)
    homo_r = primer3.calc_homodimer(rev, **thermo)
    hetero = primer3.calc_heterodimer(fwd, rev, **thermo)
    end_fr = primer3.calc_end_stability(fwd, rev, **thermo).dg
    end_rf = primer3.calc_end_stability(rev, fwd, **thermo).dg
    end_ff = primer3.calc_end_stability(fwd, fwd, **thermo).dg
    end_rr = primer3.calc_end_stability(rev, rev, **thermo).dg
    tm_f = primer3.calc_tm(fwd, **tmk)
    tm_r = primer3.calc_tm(rev, **tmk)

    out.update(
        re_forward_Tm=round(tm_f, 6), re_reverse_Tm=round(tm_r, 6),
        tm_diff=round(abs(tm_f - tm_r), 4),
        re_forward_hairpin_Tm=round(hair_f.tm, 3), re_reverse_hairpin_Tm=round(hair_r.tm, 3),
        re_forward_hairpin_found=int(bool(hair_f.structure_found)),
        re_reverse_hairpin_found=int(bool(hair_r.structure_found)),
        max_hairpin_Tm=round(max(hair_f.tm, hair_r.tm), 3),
        re_forward_homodimer_Tm=round(homo_f.tm, 3), re_reverse_homodimer_Tm=round(homo_r.tm, 3),
        re_heterodimer_Tm=round(hetero.tm, 3),
        max_dimer_Tm=round(max(homo_f.tm, homo_r.tm, hetero.tm), 3),
        re_forward_3prime_pair_dG_kcal=round(end_fr / 1000.0, 4),
        re_reverse_3prime_pair_dG_kcal=round(end_rf / 1000.0, 4),
        re_forward_3prime_self_dG_kcal=round(end_ff / 1000.0, 4),
        re_reverse_3prime_self_dG_kcal=round(end_rr / 1000.0, 4),
        min_3prime_dG_kcal=round(min(end_fr, end_rf, end_ff, end_rr) / 1000.0, 4),
    )
    out["forward_3prime_GC5"] = sum(b in "GC" for b in fwd[-5:])
    out["reverse_3prime_GC5"] = sum(b in "GC" for b in rev[-5:])
    out["forward_3prime_GC_run"] = terminal_gc_run(fwd)
    out["reverse_3prime_GC_run"] = terminal_gc_run(rev)
    out["forward_3prime_AT_run"] = terminal_at_run(fwd)
    out["reverse_3prime_AT_run"] = terminal_at_run(rev)
    out["forward_3prime_base"] = fwd[-1]
    out["reverse_3prime_base"] = rev[-1]
    out["forward_max_homopolymer"] = max_homopolymer(fwd)
    out["reverse_max_homopolymer"] = max_homopolymer(rev)
    out["forward_max_dinuc_units"] = max_dinucleotide_units(fwd)
    out["reverse_max_dinuc_units"] = max_dinucleotide_units(rev)
    out["forward_length"] = len(fwd)
    out["reverse_length"] = len(rev)
    out["re_forward_GC_percent"] = round(gc_percent(fwd), 4)
    out["re_reverse_GC_percent"] = round(gc_percent(rev), 4)

    product_bp = int(row["product_bp"])
    ssr_start = int(row["start_1based"])
    ssr_end = int(row["end_1based"])
    amp_start = int(row["amplicon_start_1based"])
    amp_end = int(row["amplicon_end_1based"])
    if len(amp) != product_bp or product_bp != amp_end - amp_start + 1:
        raise ValueError(f"{row.get('ID')} 产物长度与序列不一致")
    if not (amp.startswith(fwd) and amp.endswith(revcomp(rev))):
        raise ValueError(f"{row.get('ID')} 扩增子与引物序列不一致")
    rel0 = ssr_start - amp_start
    rel1 = ssr_end - amp_start + 1
    target_in_amp = amp[rel0:rel1]
    expected_ssr = row["motif"] * int(row["repeats"]) if row.get("motif") and row.get("repeats") else target_in_amp
    out["target_ssr_in_amplicon_matches"] = int(bool(row.get("motif")) and target_in_amp == expected_ssr)
    if not row.get("motif"):
        out["target_ssr_in_amplicon_matches"] = 1
    left_flank = amp[len(fwd):rel0]
    right_flank = amp[rel1:product_bp - len(rev)]
    out["left_flank_bp"] = len(left_flank)
    out["right_flank_bp"] = len(right_flank)
    out["amplicon_GC_percent"] = round(gc_percent(amp), 3)
    out["flank_GC_percent"] = round(gc_percent(left_flank + right_flank), 3)
    out["flank_max_homopolymer"] = max(max_homopolymer(left_flank), max_homopolymer(right_flank))
    out["flank_max_dinuc_units"] = max(max_dinucleotide_units(left_flank), max_dinucleotide_units(right_flank))

    extra = []
    for hit in scan_perfect_ssrs(amp, {2: 6, 3: 5, 4: 5, 5: 5, 6: 5}):
        if hit["end0"] <= rel0 or hit["start0"] >= rel1:
            extra.append(hit)
        elif hit["start0"] < rel0 or hit["end0"] > rel1:
            if not (hit["start0"] == rel0 and hit["end0"] == rel1):
                extra.append(hit)
    out["extra_ssr_in_amplicon"] = len(extra)
    out["extra_ssr_detail"] = ";".join(
        f"{h['motif']}x{h['repeats']}@{h['start0']+amp_start}-{h['end0']+amp_start-1}" for h in extra
    ) if extra else ""

    fwd_seed = int(_num(row, "forward_seed_hits", 0) or 0)
    rev_seed = int(_num(row, "reverse_seed_hits", 0) or 0)
    out["forward_seed_hits"] = fwd_seed
    out["reverse_seed_hits"] = rev_seed
    out["max_seed_hits"] = max(fwd_seed, rev_seed)
    out["log10_forward_seed"] = round(math.log10(max(fwd_seed, 1)), 4)
    out["log10_reverse_seed"] = round(math.log10(max(rev_seed, 1)), 4)

    penalties = {}

    def seed_side_penalty(hits: int) -> float:
        return max(0.0, math.log10(max(hits, 1)) - 3.5) * 4.0

    has_seed = ("forward_seed_hits" in row and row["forward_seed_hits"] not in (None, "")) or fwd_seed or rev_seed
    penalties["penalty_seed_log"] = min(8.0, seed_side_penalty(fwd_seed) + seed_side_penalty(rev_seed)) if has_seed else 0.0
    d_tm = abs(tm_f - tm_r)
    penalties["penalty_tm_diff"] = min(8.0, max(0.0, d_tm - 0.5) * 4.0)
    penalties["penalty_tm_opt"] = min(6.0, 1.5 * (abs(tm_f - 60.0) + abs(tm_r - 60.0)))
    penalties["penalty_gc"] = min(6.0, 0.15 * (abs(gc_percent(fwd) - 52.5) + abs(gc_percent(rev) - 52.5)))

    def hairpin_pen(tm, found) -> float:
        if not found:
            return 0.0
        return max(0.0, tm - 35.0) * 0.6

    penalties["penalty_hairpin"] = min(12.0, hairpin_pen(hair_f.tm, hair_f.structure_found) + hairpin_pen(hair_r.tm, hair_r.structure_found))
    penalties["penalty_dimer"] = min(10.0, max(0.0, max(homo_f.tm, homo_r.tm, hetero.tm) - 30.0) * 0.5)

    end_pen = 0.0
    for n_gc, gc_run, at_run, end_base in (
        (out["forward_3prime_GC5"], out["forward_3prime_GC_run"], out["forward_3prime_AT_run"], fwd[-1]),
        (out["reverse_3prime_GC5"], out["reverse_3prime_GC_run"], out["reverse_3prime_AT_run"], rev[-1]),
    ):
        if n_gc in (0, 5):
            end_pen += 3.0
        if gc_run >= 4:
            end_pen += 3.0
        elif gc_run == 3:
            end_pen += 1.0
        if at_run >= 3:
            end_pen += 1.5
        if end_base in "AT":
            end_pen += 0.5
    min_dg = min(end_fr, end_rf, end_ff, end_rr) / 1000.0
    if min_dg < -5.0:
        end_pen += min(4.0, -min_dg - 5.0)
    penalties["penalty_end3"] = min(10.0, end_pen)

    comp_pen = 0.0
    for run, dinuc in (
        (out["forward_max_homopolymer"], out["forward_max_dinuc_units"]),
        (out["reverse_max_homopolymer"], out["reverse_max_dinuc_units"]),
    ):
        if run >= 5:
            comp_pen += 2.0
        elif run == 4:
            comp_pen += 1.0
        if dinuc >= 4:
            comp_pen += 3.0
        elif dinuc == 3:
            comp_pen += 1.5
    penalties["penalty_primer_complexity"] = min(6.0, comp_pen)

    p = product_bp
    if p < 120:
        prod_pen = 6.0 + min(2.0, (120 - p) / 10.0)
    elif p < 130:
        prod_pen = 3.0 + (130 - p) / 10.0
    elif p < 150:
        prod_pen = (150 - p) / 20.0
    elif p <= 250:
        prod_pen = 0.0
    elif p <= 280:
        prod_pen = (p - 250) / 30.0
    else:
        prod_pen = 1.0 + (p - 280) / 20.0
    penalties["penalty_product"] = min(8.0, prod_pen)

    amp_pen = 2.0 * min(4, out["extra_ssr_in_amplicon"])
    if out["flank_max_homopolymer"] >= 10:
        amp_pen += 3.0
    elif out["flank_max_homopolymer"] >= 8:
        amp_pen += 1.5
    if out["flank_GC_percent"] < 25 or out["flank_GC_percent"] > 75:
        amp_pen += 2.0
    penalties["penalty_amplicon"] = min(8.0, amp_pen)

    k = int(row["motif_length"]) if row.get("motif_length") not in (None, "") else 0
    penalties["penalty_motif_stutter"] = 4.0 if k == 2 else (0.0 if k in (3, 4) else 1.0)
    reps = int(row["repeats"]) if row.get("repeats") not in (None, "") else 0
    if k == 2:
        if reps < 10:
            rep_pen = 8.0
        elif reps < 12:
            rep_pen = 2.0
        elif reps <= 25:
            rep_pen = 0.0
        else:
            rep_pen = min(3.0, (reps - 25) / 10.0)
    elif k == 3:
        if reps <= 5:
            rep_pen = 6.0
        elif reps == 6:
            rep_pen = 3.0
        elif reps == 7:
            rep_pen = 1.0
        elif reps <= 20:
            rep_pen = 0.0
        else:
            rep_pen = min(3.0, (reps - 20) / 10.0)
    elif k == 4:
        if reps <= 5:
            rep_pen = 2.0
        elif reps <= 15:
            rep_pen = 0.0
        else:
            rep_pen = min(2.0, (reps - 15) / 10.0)
    else:
        rep_pen = 2.0
    penalties["penalty_repeat_poly"] = min(10.0, rep_pen)

    gene_bonus = float(cfg["score"].get("gene_bonus") or 0.0) if row.get("gene_region") == "genic" else 0.0
    out["gene_bonus"] = gene_bonus
    for key, value in penalties.items():
        out[key] = round(value, 4)
    out["penalty_sum"] = round(sum(penalties.values()), 4)
    out["score"] = round(max(0.0, min(100.0, 100.0 - sum(penalties.values()) + gene_bonus)), 3)
    prev = row.get("score")
    out["previous_score"] = float(prev) if prev not in (None, "") else ""

    hair_max = max(hair_f.tm if hair_f.structure_found else 0, hair_r.tm if hair_r.structure_found else 0)
    is_placed = True if placed is None else (row["chrom"] in placed)
    flags = {
        "flag_tm_diff_gt1": int(d_tm > 1.0 + 1e-12),
        "flag_product_lt120": int(p < 120),
        "flag_product_outside_130_280": int(not (130 <= p <= 280)),
        "flag_hairpin_gt35": int(hair_max > 35 + 1e-12),
        "flag_hairpin_gt40": int(hair_max > 40 + 1e-12),
        "flag_dimer_gt30": int(max(homo_f.tm, homo_r.tm, hetero.tm) > 30 + 1e-12),
        "flag_dimer_gt35": int(max(homo_f.tm, homo_r.tm, hetero.tm) > 35 + 1e-12),
        "flag_end3_extreme": int(
            out["forward_3prime_GC5"] in (0, 5) or out["reverse_3prime_GC5"] in (0, 5)
            or out["forward_3prime_GC_run"] >= 4 or out["reverse_3prime_GC_run"] >= 4
        ),
        "flag_primer_homopolymer_ge5": int(out["forward_max_homopolymer"] >= 5 or out["reverse_max_homopolymer"] >= 5),
        "flag_low_repeats_tier1": int((k == 2 and reps < 10) or (k == 3 and reps < 7) or (k == 4 and reps < 5) or k not in (2, 3, 4)),
        "flag_low_repeats_strict8": int((k == 2 and reps < 12) or (k == 3 and reps < 8) or (k == 4 and reps < 6)),
        "flag_extra_ssr": int(out["extra_ssr_in_amplicon"] > 0),
        "flag_high_seed_10k": int(max(fwd_seed, rev_seed) > 10000),
        "flag_not_placed_sequence": int(not is_placed),
        "flag_target_ssr_mismatch": int(out["target_ssr_in_amplicon_matches"] != 1),
    }
    out.update(flags)
    out["pass_tier1_quality"] = int(
        is_placed and flags["flag_tm_diff_gt1"] == 0 and flags["flag_product_lt120"] == 0
        and flags["flag_hairpin_gt35"] == 0 and flags["flag_dimer_gt30"] == 0 and flags["flag_end3_extreme"] == 0
        and flags["flag_primer_homopolymer_ge5"] == 0 and flags["flag_low_repeats_tier1"] == 0
        and flags["flag_target_ssr_mismatch"] == 0 and p <= 300
    )
    out["pass_practical_quality"] = int(
        is_placed and flags["flag_tm_diff_gt1"] == 0 and flags["flag_product_lt120"] == 0
        and flags["flag_hairpin_gt40"] == 0 and flags["flag_dimer_gt35"] == 0 and flags["flag_end3_extreme"] == 0
        and flags["flag_primer_homopolymer_ge5"] == 0 and flags["flag_target_ssr_mismatch"] == 0 and p <= 300
    )
    return out


def sort_key(row) -> tuple:
    return (-float(row["score"]), str(row.get("ID") or ""))


def greedy_spaced(candidates: list, min_spacing: int, limit=None, quotas=None, first_cover=True):
    ranked = sorted(candidates, key=sort_key)
    chosen = []
    by_chrom = defaultdict(list)

    def can_add(row) -> bool:
        if quotas is not None and len(by_chrom[row["chrom"]]) >= quotas.get(row["chrom"], 0):
            return False
        if limit is not None and len(chosen) >= limit:
            return False
        for other in by_chrom[row["chrom"]]:
            if amplicon_overlap(row, other) or spacing_bp(row, other) < min_spacing:
                return False
        return True

    def add(row):
        if not can_add(row) or any(x["ID"] == row["ID"] for x in chosen):
            return False
        chosen.append(row)
        by_chrom[row["chrom"]].append(row)
        return True

    if first_cover:
        seen = set()
        for row in ranked:
            if row["chrom"] in seen:
                continue
            if add(row):
                seen.add(row["chrom"])
    for row in ranked:
        add(row)
        if limit is not None and len(chosen) >= limit:
            break
    chosen.sort(key=sort_key)
    return chosen


def panel_spacing_stats(rows: list, placed: Optional[list] = None) -> dict:
    closest = None
    n_pairs = 0
    below = {100_000: 0, 500_000: 0, 1_000_000: 0, 2_000_000: 0}
    overlaps = 0
    per = {}
    by = defaultdict(list)
    for row in rows:
        by[row["chrom"]].append(row)
    for chrom, items in by.items():
        items = sorted(items, key=lambda r: int(r["start_1based"]))
        gaps = []
        for a, b in zip(items, items[1:]):
            n_pairs += 1
            d = int(b["start_1based"]) - int(a["start_1based"])
            gaps.append(d)
            if closest is None or d < closest[0]:
                closest = (d, a["ID"], b["ID"], chrom)
            for thr in below:
                if d < thr:
                    below[thr] += 1
            if amplicon_overlap(a, b):
                overlaps += 1
        per[chrom] = {"count": len(items), "min_spacing_bp": min(gaps) if gaps else None}
    placed = list(placed) if placed is not None else sorted(by)
    return {
        "n": len(rows), "n_adjacent_pairs": n_pairs, "closest": closest,
        "adjacent_below_100kb": below[100_000], "adjacent_below_500kb": below[500_000],
        "adjacent_below_1Mb": below[1_000_000], "adjacent_below_2Mb": below[2_000_000],
        "overlapping_amplicon_pairs": overlaps, "chromosomes": per,
        "missing_units": [c for c in placed if c not in by],
        "other_sequences": [c for c in by if c not in set(placed)],
    }


def well_name(index0: int) -> str:
    if not 0 <= index0 < 96:
        return ""
    col = index0 // 8 + 1
    row = index0 % 8
    return f"{'ABCDEFGH'[row]}{col}"


def infer_lengths(rows: list, explicit: Optional[dict] = None) -> dict[str, int]:
    if explicit:
        return {str(k): int(v) for k, v in explicit.items()}
    lengths: dict[str, int] = {}
    for row in rows:
        chrom = row["chrom"]
        end = int(row.get("amplicon_end_1based") or row.get("end_1based") or 0)
        if end > lengths.get(chrom, 0):
            lengths[chrom] = end
    return lengths


def quotas_for_panel(units: list[str], lengths: dict[str, int], total: int) -> dict[str, int]:
    """Length-weighted integer quotas that sum to *total* (Hamilton / largest remainder)."""
    if not units:
        return {}
    if total <= 0:
        return {u: 0 for u in units}
    lens = [max(1, lengths.get(u, 1)) for u in units]
    s = sum(lens)
    ideal = [total * L / s for L in lens]
    base = [int(math.floor(x)) for x in ideal]
    leftover = total - sum(base)
    order = sorted(range(len(units)), key=lambda i: (ideal[i] - base[i], lens[i], units[i]), reverse=True)
    for i in order[:leftover]:
        base[i] += 1
    # Guarantee at least 1 when total >= n units
    if total >= len(units):
        for i, u in enumerate(units):
            if base[i] == 0:
                # steal from the largest quota
                j = max(range(len(units)), key=lambda k: (base[k], lens[k]))
                if base[j] > 1:
                    base[j] -= 1
                    base[i] += 1
    return {u: base[i] for i, u in enumerate(units)}


def select_96(pool: list, units: list[str], lengths: dict[str, int], min_spacing: int, target: int = 96) -> tuple[list, dict]:
    quotas = quotas_for_panel(units, lengths, target)
    by = defaultdict(list)
    for row in pool:
        by[row["chrom"]].append(row)
    chosen = []
    shortfall = {}
    for chrom in units:
        got = greedy_spaced(by.get(chrom, []), min_spacing, limit=quotas.get(chrom, 0), first_cover=False)
        chosen.extend(got)
        if len(got) < quotas.get(chrom, 0):
            shortfall[chrom] = {"got": len(got), "quota": quotas[chrom]}
    leftover = target - len(chosen)
    used = {r["ID"] for r in chosen}
    counts = Counter(r["chrom"] for r in chosen)
    cap = max(quotas.values()) + 2 if quotas else target
    if leftover > 0:
        for row in sorted(pool, key=sort_key):
            if leftover <= 0:
                break
            if row["ID"] in used or counts[row["chrom"]] >= cap:
                continue
            same = [x for x in chosen if x["chrom"] == row["chrom"]]
            if any(amplicon_overlap(row, x) or spacing_bp(row, x) < min_spacing for x in same):
                continue
            chosen.append(row)
            used.add(row["ID"])
            counts[row["chrom"]] += 1
            leftover -= 1
    chosen.sort(key=lambda r: (r["chrom"], int(r["start_1based"])))
    for i, row in enumerate(chosen):
        row["well"] = well_name(i) if len(chosen) <= 96 else ""
    meta = {
        "target": target,
        "obtained": len(chosen),
        "primary_quotas": quotas,
        "shortfall_after_primary": shortfall,
        "final_chrom_counts": dict(sorted(Counter(r["chrom"] for r in chosen).items())),
    }
    return chosen, meta
