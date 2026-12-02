"""JSON configuration with plant-aware defaults and automatic spacing."""
from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any, Optional


# Default unplaced / chromosome patterns work across common plant assemblies:
# chr01, Chr1, chromosome1, chr1A, 1A, LG02, as well as scaffold/contig/chrUn names.
DEFAULT_CHROM_REGEX = (
    r"(?i)^(?:chr(?:omosome)?|lg)[-_]?("
    r"\d{1,2}[A-Za-z]?|[XYZW]|[IVX]{1,6}"
    r")$"
)
DEFAULT_UNPLACED_REGEX = (
    r"(?i)(unplaced|unanchored|chrun|chr00|random|contig|scaffold|"
    r"super[_\s-]?scaffold|unknown|utg|tig\d)"
)

DEFAULTS: dict[str, Any] = {
    "project": {
        "name": "plant_ssr",
        "marker_prefix": "SSR",
        "species_label": "",
        "output_dir": "results",
        "force": False,
        "threads": 4,
        "log_file": "pipeline.log",
    },
    "inputs": {
        "fasta": "",
        "gff": None,
        "te_annotation": None,
        "te_annotation_format": "auto",
        "existing_misa": None,
        "existing_ssr_table": None,
    },
    "genome": {
        "chromosome_names": None,
        "chromosome_name_regex": None,
        "unplaced_name_regex": DEFAULT_UNPLACED_REGEX,
        "min_chromosome_length": 1_000_000,
        "gene_features": ["gene", "ncRNA_gene", "pseudogene"],
        "gene_feature_fallback": ["mRNA", "transcript", "CDS"],
        "strict_gff": False,
    },
    "ssr": {
        "min_repeats": {"2": 6, "3": 5, "4": 5, "5": 5, "6": 5},
        "max_motif_length": 6,
        "compound_gap": 100,
        "exclude_mononucleotide": True,
    },
    "filter": {
        "flank_bp": 150,
        "allowed_motif_lengths": [2, 3, 4, 5, 6],
        "design_min_repeats": {"2": 6, "3": 5, "4": 5, "5": 5, "6": 5},
        "require_perfect": True,
        "exclude_flank_N": True,
        "exclude_flank_softmask": False,
        "exclude_flank_te": True,
        "exclude_flank_other_ssr": True,
        "min_flank_3mer_diversity": 18,
        "max_flank_homopolymer": 8,
        "max_softmask_fraction_flank": 1.0,
    },
    "sample": {
        "target_loci": 8000,
        "bins_per_chromosome": 100,
        "bins_per_unplaced": 1,
        "max_per_bin": 8,
        "genic_target_fraction": 0.55,
        "prefer_motif_lengths": [3, 4],
    },
    "primers": {
        "num_return": 5,
        "max_pairs_per_locus_for_specificity": 2,
        "size_opt": 20,
        "size_min": 18,
        "size_max": 24,
        "tm_opt": 60,
        "tm_min": 57,
        "tm_max": 62,
        "tm_diff_max": 1.0,
        "gc_min": 40,
        "gc_max": 60,
        "product_min": 130,
        "product_max": 280,
        "max_poly_x": 4,
        "max_hairpin_th": 35.0,
        "max_dimer_th": 35.0,
        "salt_monovalent": 50.0,
        "salt_divalent": 1.5,
        "dntp": 0.6,
        "dna_conc": 50.0,
        "lowercase_masking": True,
        "require_3prime_gc": False,
    },
    "specificity": {
        "method": "auto",
        "small_genome_threshold_bp": 1_000_000_000,
        "max_group_bp": 700_000_000,
        "k": 13,
        "product_min": 50,
        "product_max": 1000,
        "min_binding_tm": 40,
        "mismatch": 1,
        "mis_start": 3,
        "mis_end": 13,
        "batch_size": 100,
        "mfeprimer_exe": "mfeprimer",
        "blastn_exe": "blastn",
        "makeblastdb_exe": "makeblastdb",
        "builtin_max_mismatches": 0,
        "builtin_require_3prime_exact": 2,
        "kmer_prescreen": True,
        "kmer_prescreen_k": 13,
        "submit_slurm": False,
    },
    "slurm": {
        "enabled": False,
        "partition": "",
        "account": "",
        "cpus": 4,
        "mem": "128G",
        "time": "12:00:00",
        "array_max_parallel": 4,
        "job_name": "plant_ssr_spec",
        "sbatch_exe": "sbatch",
        "python_exe": "python3",
        "extra_directives": [],
    },
    "score": {
        "min_spacing_bp": "auto",
        "tier2_limit": 200,
        "panel_96": 96,
        "custom_panel_size": None,
        "gene_bonus": 2.0,
        "require_unique_locus": True,
        "include_unplaced_in_panel": False,
    },
}


def deep_update(base: dict, override: dict) -> dict:
    out = copy.deepcopy(base)
    for key, val in override.items():
        if isinstance(val, dict) and isinstance(out.get(key), dict):
            out[key] = deep_update(out[key], val)
        else:
            out[key] = copy.deepcopy(val)
    return out


def _normalize_int_keys(mapping: Optional[dict]) -> Optional[dict]:
    if mapping is None:
        return None
    return {int(k): int(v) for k, v in mapping.items()}


def auto_min_spacing(genome_bp: int, median_seq_bp: Optional[int] = None) -> int:
    """Scale default inter-marker spacing with haploid genome / chromosome size."""
    if median_seq_bp is not None and 0 < median_seq_bp < 5_000_000:
        return max(10_000, int(median_seq_bp // 20))
    if genome_bp < 200_000_000:
        return 100_000
    if genome_bp < 800_000_000:
        return 500_000
    if genome_bp < 2_000_000_000:
        return 1_000_000
    return 2_000_000


def resolve_path(value: Optional[str], base: Path) -> Optional[Path]:
    if value in (None, "", "null"):
        return None
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = (base / path).resolve()
    return path


def load_config(path: Path, overrides: Optional[dict] = None) -> dict:
    path = Path(path).expanduser().resolve()
    with path.open(encoding="utf-8") as handle:
        user = json.load(handle)
    cfg = deep_update(DEFAULTS, user)
    if overrides:
        cfg = deep_update(cfg, overrides)
    cfg["_config_path"] = str(path)
    cfg["_config_dir"] = str(path.parent)
    base = path.parent
    # Resolve input / output paths relative to the config file, unless absolute.
    out = cfg["project"]["output_dir"]
    out_path = Path(out).expanduser()
    if not out_path.is_absolute():
        # If the user runs from a project dir, prefer cwd-relative output when
        # the path is a simple relative name; still interpret vs config dir
        # when the config itself uses a relative folder.
        out_path = (Path.cwd() / out_path).resolve()
    cfg["project"]["output_dir"] = str(out_path)
    for key in ("fasta", "gff", "te_annotation", "existing_misa", "existing_ssr_table"):
        cfg["inputs"][key] = str(p) if (p := resolve_path(cfg["inputs"].get(key), base)) else None
    cfg["ssr"]["min_repeats"] = _normalize_int_keys(cfg["ssr"]["min_repeats"])
    cfg["filter"]["design_min_repeats"] = _normalize_int_keys(cfg["filter"]["design_min_repeats"])
    log = cfg["project"].get("log_file") or "pipeline.log"
    log_path = Path(log).expanduser()
    if not log_path.is_absolute():
        log_path = out_path / log_path
    cfg["project"]["log_file"] = str(log_path)
    return cfg


def primer3_global_args(cfg: dict) -> dict:
    p = cfg["primers"]
    args = dict(
        PRIMER_OPT_SIZE=int(p["size_opt"]),
        PRIMER_MIN_SIZE=int(p["size_min"]),
        PRIMER_MAX_SIZE=int(p["size_max"]),
        PRIMER_OPT_TM=float(p["tm_opt"]),
        PRIMER_MIN_TM=float(p["tm_min"]),
        PRIMER_MAX_TM=float(p["tm_max"]),
        PRIMER_PAIR_MAX_DIFF_TM=float(p["tm_diff_max"]),
        PRIMER_MIN_GC=float(p["gc_min"]),
        PRIMER_MAX_GC=float(p["gc_max"]),
        PRIMER_MAX_POLY_X=int(p["max_poly_x"]),
        PRIMER_MAX_NS_ACCEPTED=0,
        PRIMER_NUM_RETURN=int(p["num_return"]),
        PRIMER_PRODUCT_SIZE_RANGE=[[int(p["product_min"]), int(p["product_max"])]],
        PRIMER_MAX_HAIRPIN_TH=float(p["max_hairpin_th"]),
        PRIMER_MAX_SELF_ANY_TH=float(p["max_dimer_th"]),
        PRIMER_MAX_SELF_END_TH=float(p["max_dimer_th"]),
        PRIMER_PAIR_MAX_COMPL_ANY_TH=float(p["max_dimer_th"]),
        PRIMER_PAIR_MAX_COMPL_END_TH=float(p["max_dimer_th"]),
        PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=1,
        PRIMER_EXPLAIN_FLAG=1,
        PRIMER_SALT_MONOVALENT=float(p["salt_monovalent"]),
        PRIMER_SALT_DIVALENT=float(p["salt_divalent"]),
        PRIMER_DNTP_CONC=float(p["dntp"]),
        PRIMER_DNA_CONC=float(p["dna_conc"]),
    )
    if p.get("lowercase_masking"):
        args["PRIMER_LOWERCASE_MASKING"] = 1
    return args


def thermo_kwargs(cfg: dict) -> dict:
    p = cfg["primers"]
    return dict(
        mv_conc=float(p["salt_monovalent"]),
        dv_conc=float(p["salt_divalent"]),
        dntp_conc=float(p["dntp"]),
        dna_conc=float(p["dna_conc"]),
    )


def tm_kwargs(cfg: dict) -> dict:
    p = cfg["primers"]
    return dict(
        mv_conc=float(p["salt_monovalent"]),
        dv_conc=float(p["salt_divalent"]),
        dna_conc=float(p["dna_conc"]),
    )


def resolved_min_spacing(cfg: dict, genome_bp: Optional[int] = None, median_seq_bp: Optional[int] = None) -> int:
    raw = cfg["score"]["min_spacing_bp"]
    if raw not in (None, "", "auto"):
        return int(raw)
    return auto_min_spacing(int(genome_bp or 0), median_seq_bp)


def stage_dir(cfg: dict, stage: str) -> Path:
    return Path(cfg["project"]["output_dir"]) / stage
