"""MISA-like exact SSR scanner and importers (MISA .misa or existing TSV)."""
from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Optional

from plant_ssr.io_utils import interval_overlaps, open_text, overlap_bp, raise_csv_field_limit

RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(RC_TABLE)[::-1]


def canonical_motif(motif: str) -> str:
    motif = motif.upper()
    rc = revcomp(motif)
    cands = [motif[i:] + motif[:i] for i in range(len(motif))]
    cands += [rc[i:] + rc[:i] for i in range(len(rc))]
    return min(cands)


def _is_periodic(motif: str) -> bool:
    """True if motif is a repeat of a shorter sub-motif (e.g. ATAT, AAAA)."""
    k = len(motif)
    for d in range(1, k):
        if k % d == 0 and motif[:d] * (k // d) == motif:
            return True
    return False


def scan_perfect_ssrs(
    seq: str,
    min_repeats: dict[int, int],
    max_motif_length: int = 6,
    exclude_mononucleotide: bool = True,
) -> list[dict]:
    """Left-to-right non-overlapping exact perfect SSRs (MISA-like).

    Positions in the returned dicts are 0-based half-open relative to *seq*.
    Motifs that are a single base (AAA as 'AA') or a shorter-period repeat
    (ATAT as a 4-mer) are skipped so they are reported at the smallest unit.
    """
    raw = seq
    up = seq.upper()
    n = len(up)
    min_k = 1
    if exclude_mononucleotide:
        min_k = 2
    hits = []
    i = 0
    while i < n:
        if up[i] not in "ACGT":
            i += 1
            continue
        best = None  # (end, k, motif, reps, start)
        for k in range(min_k, max_motif_length + 1):
            need = int(min_repeats.get(k, 0) or 0)
            if need <= 0 or i + k * need > n:
                continue
            motif = up[i:i + k]
            if any(b not in "ACGT" for b in motif):
                continue
            if _is_periodic(motif):
                continue
            reps = 1
            while i + k * (reps + 1) <= n and up[i + k * reps:i + k * (reps + 1)] == motif:
                reps += 1
            if reps >= need:
                end = i + k * reps
                # Prefer the longest stretch; on a tie, the shorter motif unit.
                if best is None or end > best[0] or (end == best[0] and k < best[1]):
                    best = (end, k, motif, reps, i)
        if best:
            end, k, motif, reps, start = best
            # soft-mask overlap in the original-case sequence
            orig = raw[start:end]
            soft = sum(ch in "acgt" for ch in orig)
            hits.append({
                "start0": start,
                "end0": end,
                "motif": motif,
                "canonical_motif": canonical_motif(motif),
                "motif_length": k,
                "repeats": reps,
                "size_bp": end - start,
                "type": f"p{k}",
                "softmasked_bp": soft,
            })
            i = end
        else:
            i += 1
    return hits


def merge_compound(hits: list[dict], compound_gap: int) -> list[dict]:
    """Merge perfect SSRs separated by <= compound_gap bases into type 'c' / 'c*'."""
    if not hits:
        return []
    ordered = sorted(hits, key=lambda h: (h["start0"], h["end0"]))
    groups = [[ordered[0]]]
    for hit in ordered[1:]:
        prev = groups[-1][-1]
        gap = hit["start0"] - prev["end0"]
        if 0 <= gap <= compound_gap:
            groups[-1].append(hit)
        else:
            groups.append([hit])
    out = []
    for group in groups:
        if len(group) == 1:
            rec = dict(group[0])
            rec["components"] = 1
            rec["SSR"] = f"({rec['motif']}){rec['repeats']}"
            out.append(rec)
            continue
        start = group[0]["start0"]
        end = group[-1]["end0"]
        parts = []
        for i, rec in enumerate(group):
            parts.append(f"({rec['motif']}){rec['repeats']}")
            if i + 1 < len(group):
                gap = group[i + 1]["start0"] - rec["end0"]
                if gap > 0:
                    parts.append(f"n{gap}")
        # c* if any interruption bases exist between motifs
        kind = "c*" if any(group[i + 1]["start0"] > group[i]["end0"] for i in range(len(group) - 1)) else "c"
        out.append({
            "start0": start,
            "end0": end,
            "motif": group[0]["motif"],
            "canonical_motif": group[0]["canonical_motif"],
            "motif_length": group[0]["motif_length"],
            "repeats": group[0]["repeats"],
            "size_bp": end - start,
            "type": kind,
            "softmasked_bp": sum(r["softmasked_bp"] for r in group),
            "components": len(group),
            "SSR": "".join(parts),
            "component_hits": group,
        })
    return out


def scan_sequence(seq: str, min_repeats: dict[int, int], max_motif_length: int = 6,
                  compound_gap: int = 100, exclude_mononucleotide: bool = True) -> list[dict]:
    perfect = scan_perfect_ssrs(seq, min_repeats, max_motif_length, exclude_mononucleotide)
    return merge_compound(perfect, compound_gap)


def parse_misa_file(path: Path, chrom: Optional[str] = None) -> list[dict]:
    """Parse a MISA 2.x TSV (ID, SSR nr., SSR type, SSR, size, start, end)."""
    raise_csv_field_limit()
    rows = []
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            name = row.get("ID") or row.get("id") or chrom
            start = int(row["start"])
            end = int(row["end"])
            typ = row.get("SSR type") or row.get("type") or ""
            ssr = row.get("SSR") or ""
            size = int(row["size"]) if row.get("size") else end - start + 1
            motif, repeats, k = _parse_misa_ssr(ssr, typ)
            rows.append({
                "chrom": name if chrom is None else (chrom or name),
                "start0": start - 1,
                "end0": end,
                "type": typ,
                "SSR": ssr,
                "size_bp": size,
                "motif": motif,
                "canonical_motif": canonical_motif(motif) if motif else "",
                "motif_length": k,
                "repeats": repeats,
                "components": 1 if typ.startswith("p") else max(1, ssr.count("(")),
                "softmasked_bp": 0,
            })
    return rows


def _parse_misa_ssr(ssr: str, typ: str) -> tuple[str, int, int]:
    # "(AT)16" or compound "(AAG)8n20(TTC)8"
    m = re.match(r"\(([ACGTNacgtn]+)\)(\d+)", ssr)
    if m:
        motif = m.group(1).upper()
        return motif, int(m.group(2)), len(motif)
    m2 = re.search(r"p(\d+)", typ)
    k = int(m2.group(1)) if m2 else 0
    return "", 0, k


def discover_misa_files(source: Path) -> list[tuple[Optional[str], Path]]:
    source = Path(source)
    if source.is_file():
        return [(None, source)]
    found = []
    for path in sorted(source.rglob("*.misa")):
        # Prefer parent directory name as chromosome if it is not generic
        chrom = path.parent.name
        if path.name.startswith("sequence"):
            found.append((chrom, path))
        else:
            found.append((path.stem, path))
    return found


def import_ssr_table(path: Path) -> list[dict]:
    """Import all_ssr_loci.tsv / eligible-style tables from earlier runs."""
    raise_csv_field_limit()
    out = []
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            start = int(row.get("start_1based") or row.get("start") or 0)
            end = int(row.get("end_1based") or row.get("end") or 0)
            typ = row.get("type") or row.get("SSR type") or "p"
            motif = (row.get("motif") or "").upper()
            repeats = int(row["repeats"]) if row.get("repeats") else 0
            k = int(row["motif_length"]) if row.get("motif_length") else (len(motif) if motif else 0)
            out.append({
                "ID": row.get("ID") or "",
                "chrom": row.get("chrom") or row.get("sequence") or row.get("ID") or "",
                "start0": start - 1 if start else 0,
                "end0": end,
                "type": typ,
                "SSR": row.get("SSR") or (f"({motif}){repeats}" if motif else ""),
                "size_bp": int(row["size_bp"]) if row.get("size_bp") else end - start + 1,
                "motif": motif,
                "canonical_motif": row.get("canonical_motif") or (canonical_motif(motif) if motif else ""),
                "motif_length": k,
                "repeats": repeats,
                "components": 1,
                "softmasked_bp": int(row.get("softmasked_bp") or 0),
                "gene_region": row.get("gene_region") or "",
            })
    return out


def annotate_loci(
    loci: list[dict],
    gene_intervals: dict,
    te_intervals: dict,
    fasta=None,
) -> list[dict]:
    for loc in loci:
        chrom = loc["chrom"]
        a, b = loc["start0"], loc["end0"]
        if gene_intervals:
            loc["gene_region"] = "genic" if interval_overlaps(gene_intervals.get(chrom, []), a, b) else "intergenic"
        else:
            loc.setdefault("gene_region", "no_annotation")
            if loc["gene_region"] in ("", None):
                loc["gene_region"] = "no_annotation"
        loc["te_overlap_bp"] = overlap_bp(te_intervals.get(chrom, []), a, b) if te_intervals else 0
        loc["te_overlap"] = int(loc["te_overlap_bp"] > 0)
        if fasta is not None and not loc.get("softmasked_bp"):
            seq = fasta.fetch(chrom, a, b)
            loc["softmasked_bp"] = sum(ch in "acgt" for ch in seq)
        loc["softmasked_overlap"] = int(int(loc.get("softmasked_bp") or 0) > 0)
    return loci


def assign_ids(loci: list[dict], prefix: str) -> list[dict]:
    """Assign stable IDs like PREFIX_chr01_SSR000001 (per-chromosome serial)."""
    counters: dict[str, int] = defaultdict(int)
    out = []
    for loc in sorted(loci, key=lambda r: (r["chrom"], r["start0"], r["end0"], r.get("type", ""))):
        if loc.get("ID"):
            out.append(loc)
            continue
        counters[loc["chrom"]] += 1
        loc = dict(loc)
        loc["ID"] = f"{prefix}_{loc['chrom']}_SSR{counters[loc['chrom']]:06d}"
        out.append(loc)
    return out


def locus_to_row(loc: dict) -> dict:
    return {
        "ID": loc.get("ID", ""),
        "chrom": loc["chrom"],
        "start_1based": loc["start0"] + 1,
        "end_1based": loc["end0"],
        "type": loc.get("type", ""),
        "SSR": loc.get("SSR", ""),
        "motif": loc.get("motif", ""),
        "canonical_motif": loc.get("canonical_motif", ""),
        "motif_length": loc.get("motif_length", ""),
        "repeats": loc.get("repeats", ""),
        "size_bp": loc.get("size_bp", loc["end0"] - loc["start0"]),
        "gene_region": loc.get("gene_region", ""),
        "te_overlap": loc.get("te_overlap", 0),
        "te_overlap_bp": loc.get("te_overlap_bp", 0),
        "softmasked_bp": loc.get("softmasked_bp", 0),
        "softmasked_overlap": loc.get("softmasked_overlap", 0),
        "components": loc.get("components", 1),
    }


def statistics(loci: list[dict], lengths: dict[str, int]) -> dict:
    types = Counter(r.get("type", "") for r in loci)
    regions = Counter(r.get("gene_region", "") for r in loci)
    motifs = Counter()
    classes = Counter()
    bychrom = Counter()
    perfect = [r for r in loci if str(r.get("type", "")).startswith("p")]
    for r in perfect:
        k = int(r.get("motif_length") or 0)
        classes[k] += 1
        if r.get("canonical_motif"):
            motifs[r["canonical_motif"]] += 1
        bychrom[r["chrom"]] += 1
    total = sum(lengths.values()) or 1
    return {
        "n_loci": len(loci),
        "n_perfect": len(perfect),
        "n_compound": sum(1 for r in loci if str(r.get("type", "")).startswith("c")),
        "types": dict(types),
        "gene_region": dict(regions),
        "motif_classes_perfect": {str(k): classes[k] for k in sorted(classes)},
        "top_canonical_motifs": motifs.most_common(20),
        "density_per_mb": round(len(loci) / (total / 1e6), 4) if total else 0,
        "per_sequence_perfect": dict(bychrom),
    }
