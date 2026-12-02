"""Genome QC, soft-mask statistics, and flexible chromosome/scaffold classification."""
from __future__ import annotations

import re
from collections import Counter
from typing import Optional

from plant_ssr.io_utils import FastaStore, iter_fasta


# Conservative built-in chromosome pattern (case-insensitive):
#   chr1, chr01, Chr1A, chromosome_2, LG04, lg-12, 1A, 12
# Unplaced names are subtracted first so "scaffold_chr1" or "chrUn1" are not called chromosomes.
DEFAULT_CHROM_REGEX = re.compile(
    r"(?ix)^(?:chr(?:omosome)?|lg)[-_]?(\d{1,2}[A-Za-z]?|[XYZW]|[IVX]{1,6})$"
    r"|^(\d{1,2}[A-Za-z])$"  # wheat-style 1A, 3B (letter required to avoid contig '1'..'999')
)


def n50_from_lengths(lengths: list[int]) -> int:
    if not lengths:
        return 0
    total = sum(lengths)
    acc = 0
    for L in sorted(lengths, reverse=True):
        acc += L
        if acc * 2 >= total:
            return L
    return sorted(lengths)[-1]


def sequence_composition(seq: str) -> dict:
    n = len(seq)
    counts = Counter(seq)
    acgt = sum(counts[b] for b in "ACGTacgt")
    n_bases = counts["N"] + counts["n"]
    soft = sum(counts[b] for b in "acgt")
    other = n - acgt - n_bases
    gc = counts["G"] + counts["C"] + counts["g"] + counts["c"]
    return {
        "length_bp": n,
        "N_bp": n_bases,
        "softmasked_bp": soft,
        "softmasked_fraction": (soft / n) if n else 0.0,
        "GC_bp": gc,
        "GC_fraction": (gc / acgt) if acgt else 0.0,
        "non_ACGTN_bp": other,
    }


def classify_sequences(
    names: list[str],
    lengths: dict[str, int],
    *,
    chromosome_names: Optional[list[str]] = None,
    chromosome_name_regex: Optional[str] = None,
    unplaced_name_regex: Optional[str] = None,
    min_chromosome_length: int = 1_000_000,
) -> dict[str, str]:
    """Return {seq_name: 'chromosome'|'principal_scaffold'|'unplaced'}.

    Rules (first match wins after explicit lists):
    1. Explicit chromosome_names list, if given.
    2. Unplaced regex (chrUn, contig, scaffold, Super_scaffold, ...).
    3. User chromosome regex, or the built-in plant chromosome pattern
       AND length >= min_chromosome_length (length gate skipped when a
       user regex is provided, so small test / Arabidopsis chroms work).
    4. If still no chromosomes, sequences >= min_chromosome_length become
       principal_scaffold (for panel balancing when the assembly has no
       chromosome-level names). Remaining sequences are unplaced.
    5. If nothing passes the length gate (tiny test genomes), all sequences
       are principal_scaffold so the pipeline still runs.
    """
    category: dict[str, str] = {}
    unplaced_re = re.compile(unplaced_name_regex) if unplaced_name_regex else None
    user_chrom_re = re.compile(chromosome_name_regex) if chromosome_name_regex else None
    explicit = set(chromosome_names) if chromosome_names else None

    for name in names:
        if explicit is not None:
            category[name] = "chromosome" if name in explicit else "unplaced"
            # still let unplaced regex reclassify leftovers? explicit list is source of truth
            if explicit is not None and name not in explicit and unplaced_re and unplaced_re.search(name):
                category[name] = "unplaced"
            elif explicit is not None and name not in explicit:
                category[name] = "unplaced"
            continue
        if unplaced_re and unplaced_re.search(name):
            category[name] = "unplaced"
            continue
        is_chrom = False
        if user_chrom_re:
            is_chrom = bool(user_chrom_re.search(name) or user_chrom_re.fullmatch(name))
            if is_chrom:
                category[name] = "chromosome"
                continue
        else:
            if DEFAULT_CHROM_REGEX.fullmatch(name) and lengths.get(name, 0) >= min_chromosome_length:
                category[name] = "chromosome"
                continue
            if DEFAULT_CHROM_REGEX.fullmatch(name):
                # Named like a chromosome but shorter than the length gate:
                # still treat as chromosome (Arabidopsis / test genomes).
                category[name] = "chromosome"
                continue
        category[name] = "unplaced"

    if explicit is None and not any(v == "chromosome" for v in category.values()):
        long_ones = [n for n in names if lengths.get(n, 0) >= min_chromosome_length]
        if long_ones:
            for n in long_ones:
                if category.get(n) != "unplaced" or not (unplaced_re and unplaced_re.search(n)):
                    category[n] = "principal_scaffold"
            # If EVERY name was caught by the unplaced regex (all scaffolds),
            # promote the longest ones to principal_scaffold anyway.
            if not any(v == "principal_scaffold" for v in category.values()):
                for n in long_ones:
                    category[n] = "principal_scaffold"
        else:
            for n in names:
                category[n] = "principal_scaffold"
    return category


def summarize_genome(fasta, names: list[str], lengths: dict[str, int], categories: dict[str, str]) -> dict:
    rows = []
    totals = Counter()
    soft_bp = 0
    n_bp = 0
    gc_bp = 0
    acgt_bp = 0
    other_bp = 0
    # Stream once if we have a path; otherwise fetch per sequence.
    if hasattr(fasta, "fasta"):
        for name, seq in iter_fasta(fasta.fasta):
            comp = sequence_composition(seq)
            cat = categories.get(name, "unplaced")
            rows.append({
                "sequence": name,
                "length_bp": comp["length_bp"],
                "category": cat,
                "N_bp": comp["N_bp"],
                "softmasked_bp": comp["softmasked_bp"],
                "softmasked_fraction": f"{comp['softmasked_fraction']:.6f}",
                "GC_fraction": f"{comp['GC_fraction']:.6f}",
                "non_ACGTN_bp": comp["non_ACGTN_bp"],
            })
            totals[cat] += 1
            totals[f"{cat}_bp"] += comp["length_bp"]
            soft_bp += comp["softmasked_bp"]
            n_bp += comp["N_bp"]
            gc_bp += comp["GC_bp"]
            acgt_bp += (comp["length_bp"] - comp["N_bp"] - comp["non_ACGTN_bp"])
            other_bp += comp["non_ACGTN_bp"]
    else:
        raise ValueError("summarize_genome 需要 FastaStore")
    length_list = [lengths[n] for n in names]
    total_bp = sum(length_list)
    stats = {
        "n_sequences": len(names),
        "total_bp": total_bp,
        "N50": n50_from_lengths(length_list),
        "N_bp": n_bp,
        "softmasked_bp": soft_bp,
        "softmasked_fraction": (soft_bp / total_bp) if total_bp else 0.0,
        "GC_fraction": (gc_bp / acgt_bp) if acgt_bp else 0.0,
        "non_ACGTN_bp": other_bp,
        "n_chromosomes": totals["chromosome"],
        "chromosome_bp": totals["chromosome_bp"],
        "n_principal_scaffolds": totals["principal_scaffold"],
        "principal_scaffold_bp": totals["principal_scaffold_bp"],
        "n_unplaced": totals["unplaced"],
        "unplaced_bp": totals["unplaced_bp"],
        "has_chromosome_level": totals["chromosome"] > 0,
        "panel_units": "chromosome" if totals["chromosome"] > 0 else "principal_scaffold",
    }
    return {"rows": rows, "stats": stats}


def placed_names(categories: dict[str, str]) -> list[str]:
    """Sequences used for balanced panel coverage."""
    chroms = [n for n, c in categories.items() if c == "chromosome"]
    if chroms:
        return chroms
    return [n for n, c in categories.items() if c == "principal_scaffold"]
