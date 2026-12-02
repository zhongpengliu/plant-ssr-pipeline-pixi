#!/usr/bin/env python3
"""Unit tests + end-to-end smoke test + optional real top500 panel check."""
from __future__ import annotations

import argparse
import json
import random
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from plant_ssr.config import auto_min_spacing, load_config
from plant_ssr.genome import classify_sequences, n50_from_lengths, sequence_composition
from plant_ssr.io_utils import FastaStore, raise_csv_field_limit, write_json
from plant_ssr.specificity import plan_index_groups
from plant_ssr.ssr_scan import canonical_motif, scan_sequence, scan_perfect_ssrs


def assert_true(cond, msg):
    if not cond:
        raise AssertionError(msg)


def test_csv_limit():
    raise_csv_field_limit()
    import csv
    assert_true(csv.field_size_limit() >= 10_000_000, "csv.field_size_limit too small")


def test_ssr_scanner():
    pad = "CGTAGCATTGACCTGGATAC" * 5  # non-tandem, not itself an SSR
    seq = pad + "AT" * 10 + pad
    hits = scan_perfect_ssrs(seq, {2: 6, 3: 5, 4: 5, 5: 5, 6: 5})
    assert_true(len(hits) == 1, f"expected 1 AT SSR, got {hits}")
    assert_true(hits[0]["motif"] == "AT" and hits[0]["repeats"] == 10, hits[0])

    # mononucleotide excluded
    seq2 = pad + "A" * 20 + pad
    hits2 = scan_perfect_ssrs(seq2, {2: 6, 3: 5, 4: 5}, exclude_mononucleotide=True)
    assert_true(hits2 == [], f"mono should be ignored: {hits2}")

    # compound
    mid = "AT" * 10 + "NNCGATGCACTAGTCGATCGNN" + "GAA" * 8
    seq3 = pad + mid + pad
    loc = scan_sequence(seq3, {2: 6, 3: 5, 4: 5, 5: 5, 6: 5}, compound_gap=100)
    assert_true(any(r["type"].startswith("c") for r in loc), f"compound not merged: {loc}")

    # tetra, not reported as 2x dimer of period-2 inside GATA? GATA is not periodic
    seq4 = pad + "GATA" * 8 + pad
    hits4 = scan_perfect_ssrs(seq4, {2: 6, 3: 5, 4: 5})
    assert_true(len(hits4) == 1 and hits4[0]["motif_length"] == 4 and hits4[0]["repeats"] == 8, hits4)

    assert_true(canonical_motif("GAA") == canonical_motif("TTC"), "canonical RC failed")
    print("PASS test_ssr_scanner")


def test_classification():
    names = ["chr01", "Chr2", "chr1A", "LG04", "chrUn1", "Super_scaffold_12", "contig_99", "scaffold_1"]
    lengths = {n: 50_000_000 if "chr" in n.lower() or n.startswith("LG") else 2_000_000 for n in names}
    lengths["chrUn1"] = 200_000
    cat = classify_sequences(names, lengths, unplaced_name_regex=r"(?i)(unplaced|chrun|contig|scaffold|super[_\s-]?scaffold)")
    assert_true(cat["chr01"] == "chromosome", cat)
    assert_true(cat["Chr2"] == "chromosome", cat)
    assert_true(cat["chr1A"] == "chromosome", cat)
    assert_true(cat["LG04"] == "chromosome", cat)
    assert_true(cat["chrUn1"] == "unplaced", cat)
    assert_true(cat["Super_scaffold_12"] == "unplaced", cat)
    assert_true(cat["contig_99"] == "unplaced", cat)

    # Scaffold-only assembly: no chromosome names, promote long scaffolds
    sc = [f"scaffold_{i}" for i in range(1, 6)]
    lens = {s: 20_000_000 if i < 3 else 100_000 for i, s in enumerate(sc)}
    cat2 = classify_sequences(sc, lens, unplaced_name_regex=r"(?i)scaffold")
    assert_true(any(v == "principal_scaffold" for v in cat2.values()), cat2)
    assert_true(cat2["scaffold_1"] == "principal_scaffold", cat2)
    print("PASS test_classification")


def test_spacing_auto():
    assert_true(auto_min_spacing(135_000_000) == 100_000, "arabidopsis-like")
    assert_true(auto_min_spacing(430_000_000) == 500_000, "rice-like")
    assert_true(auto_min_spacing(5_400_000_000) == 2_000_000, "multi-gb")
    print("PASS test_spacing_auto")


def test_index_grouping():
    # Small genome: always one group, never a fixed 19
    small = {f"chr{i}": 30_000_000 for i in range(1, 13)}  # 360 Mb
    g1 = plan_index_groups(small, small_genome_threshold_bp=1_000_000_000, max_group_bp=700_000_000)
    assert_true(len(g1) == 1 and g1[0]["group_id"] == "all", g1)
    assert_true(g1[0]["strategy"] == "single_index_small_genome", g1)

    # Large Ophiopogon-like: 18 long chroms + 6 tiny unplaced, total ~5.4 Gb
    # Must NOT be hardcoded to 19 groups; bin-pack by max_group_bp
    lengths = {f"chr{i:02d}": 300_000_000 for i in range(1, 19)}
    lengths["chr01"] = 621_000_000
    lengths["chr02"] = 440_000_000
    for i in range(1, 7):
        lengths[f"chrUn{i}"] = 50_000
    g2 = plan_index_groups(lengths, small_genome_threshold_bp=1_000_000_000, max_group_bp=700_000_000)
    assert_true(len(g2) >= 2, f"large genome should be split, got {len(g2)}")
    assert_true(all(g["strategy"] == "binpack_large_genome" for g in g2), g2)
    assert_true(sum(g["total_bp"] for g in g2) == sum(lengths.values()), "bp lost in packing")
    all_seq = [s for g in g2 for s in g["sequences"]]
    assert_true(sorted(all_seq) == sorted(lengths), "sequence missing from groups")
    # A sequence longer than max_group_bp gets its own group
    huge = {"chrA": 2_000_000_000, "chrB": 100_000_000, "chrC": 100_000_000}
    g3 = plan_index_groups(huge, small_genome_threshold_bp=1_000_000_000, max_group_bp=700_000_000)
    assert_true(any(g["sequences"] == ["chrA"] for g in g3), g3)
    print(f"PASS test_index_grouping (large example produced {len(g2)} groups, not a hardcoded 19)")


def test_n50_softmask():
    assert_true(n50_from_lengths([10, 20, 30, 40]) == 30, n50_from_lengths([10, 20, 30, 40]))
    comp = sequence_composition("ACGT" + "acgt" + "NNNN")
    assert_true(comp["softmasked_bp"] == 4, comp)
    assert_true(comp["N_bp"] == 4, comp)
    print("PASS test_n50_softmask")


def _complex_dna(rng: random.Random, n: int) -> str:
    """High-complexity uppercase DNA without long SSRs / homopolymers."""
    alphabet = "ACGT"
    for _ in range(200):
        seq = []
        while len(seq) < n:
            b = rng.choice(alphabet)
            if len(seq) >= 3 and seq[-1] == seq[-2] == seq[-3] == b:
                continue
            # avoid starting a long dinucleotide run
            if len(seq) >= 8 and seq[-2] == b and seq[-1] == seq[-3]:
                continue
            seq.append(b)
        s = "".join(seq)
        if not scan_perfect_ssrs(s, {2: 6, 3: 5, 4: 5, 5: 5, 6: 5}):
            return s
    return s


def _write_fasta(path: Path, records: dict[str, str]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in records.items():
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                handle.write(seq[i:i + 60] + "\n")


def build_mini_genome(folder: Path) -> dict:
    rng = random.Random(20261202)
    lengths = {"chr1": 80000, "chr2": 70000, "chr3": 60000, "scaffold_unplaced": 12000}
    seqs = {n: list(_complex_dna(rng, L)) for n, L in lengths.items()}

    def place(chrom, pos0, insert: str):
        seqs[chrom][pos0:pos0 + len(insert)] = list(insert)

    def locus(motif, reps, flank=220):
        return _complex_dna(rng, flank) + motif * reps + _complex_dna(rng, flank)

    # chr1: genic tri, tetra, tight-spaced pair, compound, and a 'duplicated' locus
    gaa = locus("GAA", 12)
    place("chr1", 8000, gaa)          # genic
    place("chr1", 25000, locus("GATA", 8))
    tight_a = locus("ATC", 10)
    tight_b = locus("AAG", 11)
    place("chr1", 40000, tight_a)
    place("chr1", 40000 + 400, tight_b)  # ~400 bp apart, should not both enter a 10 kb panel
    compound = _complex_dna(rng, 220) + "AAG" * 8 + "CGTACGTACGTACGTACGTA" + "TTC" * 8 + _complex_dna(rng, 220)
    place("chr1", 55000, compound)
    dup = locus("CTG", 10)
    place("chr1", 68000, dup)
    dup_pos = 68000

    # chr2: unique loci + an exact copy of the chr1 duplicated window (off-target)
    place("chr2", 9000, locus("GAG", 11))
    place("chr2", 28000, locus("ATCC", 7))
    place("chr2", 50000, "".join(seqs["chr1"][dup_pos:dup_pos + len(dup)]))

    # chr3: genic tetra, dinucleotide, and a TE-masked SSR
    place("chr3", 10000, locus("TCC", 9))
    place("chr3", 30000, locus("AT", 16))
    te_ssr = locus("GAA", 9)
    # soft-mask a TE window overlapping this locus flanks
    te_start = 45000
    place("chr3", te_start, te_ssr)
    for i in range(te_start, te_start + len(te_ssr)):
        seqs["chr3"][i] = seqs["chr3"][i].lower()

    records = {n: "".join(s) for n, s in seqs.items()}
    fasta = folder / "mini_plant.fa"
    _write_fasta(fasta, records)

    # GFF3: genes covering some SSRs; also an mRNA-only check is not needed here
    gff = folder / "mini_plant.gff3"
    with gff.open("w", encoding="utf-8") as handle:
        handle.write("##gff-version 3\n")
        handle.write("chr1\tmini\tgene\t8001\t9000\t.\t+\t.\tID=gene1\n")
        handle.write("chr1\tmini\tmRNA\t8001\t9000\t.\t+\t.\tID=m1;Parent=gene1\n")
        handle.write("chr3\tmini\tgene\t10001\t11000\t.\t+\t.\tID=gene3\n")
        handle.write("chr3\tmini\texon\t10001\t11000\t.\t+\t.\tParent=gene3\n")

    tebed = folder / "mini_te.bed"
    # 0-based half-open TE over the soft-masked window
    with tebed.open("w", encoding="utf-8") as handle:
        handle.write(f"chr3\t{te_start}\t{te_start + len(te_ssr)}\n")

    # bare-bones GFF without 'gene' (fallback test written separately as a snippet file)
    gff_mrna = folder / "mini_mrna_only.gff3"
    with gff_mrna.open("w", encoding="utf-8") as handle:
        handle.write("##gff-version 3\n")
        handle.write("chr2\tmini\tmRNA\t9001\t10000\t.\t+\t.\tID=mRNA2\n")

    return {
        "fasta": fasta, "gff": gff, "te": tebed, "gff_mrna": gff_mrna,
        "dup_id_hint": ("chr1", dup_pos + 1),
    }


def write_smoke_config(folder: Path, mini: dict) -> Path:
    cfg = {
        "project": {
            "name": "mini_plant_smoke",
            "marker_prefix": "MINI",
            "species_label": "synthetic_test_plant",
            "output_dir": str(folder / "results"),
            "threads": 1,
            "force": True,
        },
        "inputs": {
            "fasta": str(mini["fasta"]),
            "gff": str(mini["gff"]),
            "te_annotation": str(mini["te"]),
            "te_annotation_format": "bed",
        },
        "genome": {
            "chromosome_name_regex": r"^chr\d+$",
            "unplaced_name_regex": r"(?i)(scaffold|unplaced|contig)",
            "min_chromosome_length": 1000,
        },
        "filter": {
            "flank_bp": 150,
            "design_min_repeats": {"2": 6, "3": 8, "4": 6},
            "exclude_flank_te": True,
            "exclude_flank_softmask": False,
            "min_flank_3mer_diversity": 12,
            "max_flank_homopolymer": 8,
        },
        "sample": {
            "target_loci": 40,
            "bins_per_chromosome": 8,
            "max_per_bin": 4,
            "genic_target_fraction": 0.4,
            "prefer_motif_lengths": [3, 4],
        },
        "primers": {
            "num_return": 5,
            "max_pairs_per_locus_for_specificity": 2,
            "product_min": 120,
            "product_max": 300,
            "tm_diff_max": 1.0,
            "max_hairpin_th": 40,
            "max_dimer_th": 40,
            "lowercase_masking": True,
        },
        "specificity": {
            "method": "builtin",
            "small_genome_threshold_bp": 1000000000,
            "kmer_prescreen": True,
            "builtin_max_mismatches": 0,
            "builtin_require_3prime_exact": 0,
        },
        "score": {
            "min_spacing_bp": 10000,
            "tier2_limit": 12,
            "panel_96": 6,
            "require_unique_locus": True,
            "include_unplaced_in_panel": False,
        },
    }
    path = folder / "smoke.json"
    write_json(path, cfg)
    return path


def run_smoke(workdir: Path) -> dict:
    from plant_ssr.config import load_config
    from plant_ssr.io_utils import setup_logging, read_json, read_tsv
    from plant_ssr.stages import (
        stage_prepare_genome, stage_find_ssrs, stage_filter_and_sample,
        stage_design_primers, stage_check_specificity, stage_score_and_select, stage_report,
    )
    from plant_ssr.io_utils import load_gene_intervals

    mini = build_mini_genome(workdir)
    cfg_path = write_smoke_config(workdir, mini)
    cfg = load_config(cfg_path)
    setup_logging(Path(cfg["project"]["log_file"]))

    p1 = stage_prepare_genome(cfg)
    assert_true(p1["stats"]["n_sequences"] == 4, p1)
    assert_true(p1["stats"]["softmasked_bp"] > 0, "soft-mask not detected")
    assert_true(p1["categories_counts"]["chromosome"] == 3, p1)
    assert_true(p1["categories_counts"]["unplaced"] == 1, p1)
    assert_true("sha256" in p1["provenance"]["fasta"], p1)

    # GFF fallback: mRNA-only file should be accepted
    intervals, meta = load_gene_intervals(mini["gff_mrna"], ["gene"], ["mRNA", "transcript", "CDS"], None, False)
    assert_true(meta["used_fallback_features"] is True, meta)
    assert_true("chr2" in intervals, intervals)

    p2 = stage_find_ssrs(cfg)
    assert_true(p2["n_loci"] >= 8, f"too few SSRs: {p2}")
    assert_true(p2["statistics"]["n_compound"] >= 1, f"compound missing: {p2}")

    p3 = stage_filter_and_sample(cfg)
    assert_true(p3["prefilter_passed"] >= 3, p3)
    assert_true(p3["filter_counts"].get("flank_te", 0) >= 1 or p3["selected"] >= 1, "TE filter not exercised and no selected loci")

    p4 = stage_design_primers(cfg)
    assert_true(p4["pairs_designed"] >= 3, f"primer design produced too few pairs: {p4}")
    assert_true(p4["primer_num_return"] == 5, p4)

    p5 = stage_check_specificity(cfg)
    assert_true(p5["method"] == "builtin", p5)
    assert_true(p5["n_groups"] == 1, "mini genome must use a single index group")
    assert_true(p5["pairs"] >= 1, p5)
    # The duplicated window should cause at least one FAIL if that locus was designed
    audit = read_tsv(Path(cfg["project"]["output_dir"]) / "05_specificity" / "specificity_audit.tsv")
    n_fail_multi = sum(r.get("failure_reason") == "multiple_or_zero_amplicon_loci" for r in audit)
    n_pass = sum(r.get("specificity") == "PASS" for r in audit)
    assert_true(n_pass >= 1, f"no unique primers passed ePCR: fail={n_fail_multi} audit={len(audit)}")

    p6 = stage_score_and_select(cfg)
    assert_true(p6["ok"] is True, p6)
    assert_true(p6["min_spacing_bp"] == 10000, p6)
    assert_true(p6["tier1"]["spacing"]["overlapping_amplicon_pairs"] == 0, p6)
    assert_true(p6["tier2"]["spacing"]["overlapping_amplicon_pairs"] == 0, p6)
    assert_true(p6["panel96"]["spacing"]["overlapping_amplicon_pairs"] == 0, p6)
    # tight-spaced pair should not both appear
    for key in ("tier1", "tier2", "panel96"):
        closest = p6[key]["spacing"].get("closest")
        if closest:
            assert_true(closest[0] >= 10000, f"{key} spacing {closest}")

    p7 = stage_report(cfg)
    report = Path(p7["report"])
    assert_true(report.is_file() and report.stat().st_size > 200, report)
    text = report.read_text(encoding="utf-8")
    assert_true("SSR" in text and "特异性" in text, "report incomplete")

    print("PASS end-to-end smoke test")
    print(json.dumps({
        "ssr_loci": p2["n_loci"],
        "prefilter_passed": p3["prefilter_passed"],
        "pairs_designed": p4["pairs_designed"],
        "specificity_passed": p5["passed"],
        "specificity_failed": p5["failed"],
        "multi_locus_fails": n_fail_multi,
        "unique_scored": p6["n_unique"],
        "tier1": p6["tier1"]["n"],
        "tier2": p6["tier2"]["n"],
        "panel96": p6["panel96"]["n"],
        "report": p7["report"],
    }, ensure_ascii=False, indent=2))
    return {"prepare": p1, "ssr": p2, "sample": p3, "design": p4, "spec": p5, "panels": p6, "report": p7}


def run_real_top500(primers: Path, output: Path) -> dict:
    from plant_ssr.config import load_config
    from plant_ssr.io_utils import setup_logging, read_tsv, write_json
    from plant_ssr.stages import stage_score_and_select, stage_report

    output.mkdir(parents=True, exist_ok=True)
    cfg_path = output / "real_check.json"
    write_json(cfg_path, {
        "project": {
            "name": "real_top500_rescore",
            "marker_prefix": "OPL",
            "species_label": "Ophiopogon planiscapus (read-only rescore)",
            "output_dir": str(output),
            "force": True,
            "threads": 1,
        },
        "score": {
            "min_spacing_bp": 2000000,
            "tier2_limit": 200,
            "panel_96": 96,
            "require_unique_locus": True,
            "include_unplaced_in_panel": False,
            "gene_bonus": 2.0,
        },
        "genome": {
            "unplaced_name_regex": r"(?i)(unplaced|chrun|contig|scaffold)",
        },
    })
    cfg = load_config(cfg_path)
    setup_logging(Path(cfg["project"]["log_file"]))
    validation = stage_score_and_select(cfg, primers_path=Path(primers), output_dir=output)
    stage_report(cfg, output_dir=output)
    assert_true(Path(primers).is_file(), "source primers missing")
    # confirm we did not need to touch the source: size stable by not opening write
    assert_true(validation["ok"] is True, validation)
    assert_true(validation["min_spacing_bp"] == 2_000_000, validation)
    assert_true(validation["n_input"] == 500, f"expected 500 rows, got {validation['n_input']}")
    for key in ("tier1", "tier2", "panel96"):
        sp = validation[key]["spacing"]
        assert_true(sp["overlapping_amplicon_pairs"] == 0, f"{key} overlaps")
        if sp.get("closest"):
            assert_true(sp["closest"][0] >= 2_000_000, f"{key} spacing {sp['closest']}")
    panel = read_tsv(output / "06_panels" / "panel_96well_ready.tsv")
    wells = [r["well"] for r in panel]
    assert_true(len(wells) == len(set(wells)), "duplicate wells")
    print("PASS real top500 rescore")
    print(json.dumps({
        "n_input": validation["n_input"],
        "n_unique": validation["n_unique"],
        "tier1": validation["tier1"]["n"],
        "tier2": validation["tier2"]["n"],
        "panel96": validation["panel96"]["n"],
        "min_spacing_bp": validation["min_spacing_bp"],
        "ok": validation["ok"],
        "output": str(output),
    }, ensure_ascii=False, indent=2))
    return validation


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-dir", default="", help="directory for the mini-genome smoke test")
    parser.add_argument("--real-top500", default="", help="path to top500_primers.tsv (read-only)")
    parser.add_argument("--real-output", default="", help="output dir for the real top500 check")
    parser.add_argument("--skip-smoke", action="store_true")
    parser.add_argument("--skip-units", action="store_true")
    args = parser.parse_args(argv)

    if not args.skip_units:
        test_csv_limit()
        test_ssr_scanner()
        test_classification()
        test_spacing_auto()
        test_index_grouping()
        test_n50_softmask()

    if not args.skip_smoke:
        if args.smoke_dir:
            work = Path(args.smoke_dir)
            work.mkdir(parents=True, exist_ok=True)
            run_smoke(work)
        else:
            with tempfile.TemporaryDirectory(prefix="plant_ssr_smoke_") as tmp:
                run_smoke(Path(tmp))

    if args.real_top500:
        out = Path(args.real_output) if args.real_output else ROOT / "tests" / "out_real_check"
        run_real_top500(Path(args.real_top500), out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
