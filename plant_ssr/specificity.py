"""Specificity: genome-size-aware index grouping, built-in ePCR, MFEprimer, Slurm."""
from __future__ import annotations

import collections
import csv
import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Iterable, Optional

from plant_ssr.io_utils import write_json, write_tsv
from plant_ssr.ssr_scan import revcomp


def plan_index_groups(
    lengths: dict[str, int],
    *,
    small_genome_threshold_bp: int = 1_000_000_000,
    max_group_bp: int = 700_000_000,
    sequence_order: Optional[list[str]] = None,
) -> list[dict]:
    """Plan MFEprimer / ePCR index groups.

    - Genome < threshold: a single group containing every sequence.
    - Genome >= threshold: first-fit decreasing bin packing into groups of
      at most max_group_bp. A single sequence longer than the cap gets its
      own group. The number of groups is never hard-coded.
    """
    names = list(sequence_order) if sequence_order else list(lengths)
    total = sum(lengths[n] for n in names)
    if total < small_genome_threshold_bp:
        return [{
            "group_id": "all",
            "sequences": list(names),
            "total_bp": total,
            "strategy": "single_index_small_genome",
        }]
    items = sorted(((n, lengths[n]) for n in names), key=lambda x: (-x[1], x[0]))
    bins: list[dict] = []
    for name, length in items:
        if length >= max_group_bp:
            bins.append({"sequences": [name], "total_bp": length})
            continue
        placed = False
        for bucket in bins:
            if bucket["total_bp"] + length <= max_group_bp:
                bucket["sequences"].append(name)
                bucket["total_bp"] += length
                placed = True
                break
        if not placed:
            bins.append({"sequences": [name], "total_bp": length})
    groups = []
    for i, bucket in enumerate(bins, 1):
        groups.append({
            "group_id": f"group{i:02d}",
            "sequences": bucket["sequences"],
            "total_bp": bucket["total_bp"],
            "strategy": "binpack_large_genome",
        })
    return groups


def write_group_manifest(path: Path, groups: list[dict]) -> None:
    rows = [
        {
            "group_id": g["group_id"],
            "n_sequences": len(g["sequences"]),
            "total_bp": g["total_bp"],
            "strategy": g.get("strategy", ""),
            "sequences": ",".join(g["sequences"]),
        }
        for g in groups
    ]
    write_tsv(path, rows)


def kmer_counts(fasta, k: int = 13, both_strands: bool = True) -> dict[str, int]:
    """Count exact k-mers across the genome (upper-case). For prescreen / tests."""
    counts: dict[str, int] = collections.Counter()
    for name in fasta.names:
        seq = fasta.fetch_upper(name)
        n = len(seq)
        for i in range(0, n - k + 1):
            mer = seq[i:i + k]
            if "N" in mer:
                continue
            counts[mer] += 1
            if both_strands:
                counts[revcomp(mer)] += 1
    return counts


def primer_3prime_kmer_hits(primer: str, counts: dict[str, int], k: int = 13) -> int:
    mer = primer.upper()[-k:]
    if len(mer) < k:
        return 0
    return int(counts.get(mer, 0))


def _find_bindings(seq: str, primer: str, max_mismatches: int, require_3prime_exact: int) -> list[int]:
    """Return 0-based start positions of primer sites on this strand."""
    k = len(primer)
    n = len(seq)
    if k == 0 or n < k:
        return []
    tail = require_3prime_exact
    hits = []
    primer = primer.upper()
    if max_mismatches <= 0 and tail <= 0:
        start = 0
        while True:
            i = seq.find(primer, start)
            if i < 0:
                break
            hits.append(i)
            start = i + 1
        return hits
    for i in range(0, n - k + 1):
        window = seq[i:i + k]
        if "N" in window:
            continue
        if tail > 0 and window[-tail:] != primer[-tail:]:
            continue
        mismatches = sum(a != b for a, b in zip(window, primer))
        if mismatches <= max_mismatches:
            hits.append(i)
    return hits


def builtin_epcr_pair(
    fasta,
    fwd: str,
    rev: str,
    product_min: int,
    product_max: int,
    max_mismatches: int = 0,
    require_3prime_exact: int = 2,
) -> list[dict]:
    """Predict F+R amplicons on the whole genome (either orientation)."""
    fwd = fwd.upper()
    rev = rev.upper()
    rc_fwd = revcomp(fwd)
    rc_rev = revcomp(rev)
    products = []
    for name in fasta.names:
        seq = fasta.fetch_upper(name)
        f_plus = _find_bindings(seq, fwd, max_mismatches, require_3prime_exact)
        r_plus = _find_bindings(seq, rc_rev, max_mismatches, require_3prime_exact)
        # Orientation 1: F on plus, R on minus (rc(rev) on plus), F left of R 3' end
        for fs in f_plus:
            f_end = fs + len(fwd)  # 0-based exclusive end of F
            for rs in r_plus:
                r_end = rs + len(rev)
                # 3' of F is at f_end; 3' of R (on plus, the start of rc(rev)) is rs
                # Product is from fs to r_end
                if r_end <= fs:
                    continue
                size = r_end - fs
                if product_min <= size <= product_max:
                    products.append({
                        "chrom": name,
                        "ampStart": fs + 1,
                        "ampEnd": r_end,
                        "ampSize": size,
                        "orientation": "FR",
                    })
        # Orientation 2: R on plus, F on minus
        r_as_f = _find_bindings(seq, rev, max_mismatches, require_3prime_exact)
        f_on_minus = _find_bindings(seq, rc_fwd, max_mismatches, require_3prime_exact)
        for rs in r_as_f:
            for fs in f_on_minus:
                f_end = fs + len(fwd)
                if f_end <= rs:
                    continue
                size = f_end - rs
                if product_min <= size <= product_max:
                    products.append({
                        "chrom": name,
                        "ampStart": rs + 1,
                        "ampEnd": f_end,
                        "ampSize": size,
                        "orientation": "RF",
                    })
    return products


def run_builtin_specificity(fasta, pairs: list[dict], cfg: dict) -> list[dict]:
    """Evaluate each primer pair with the built-in exact/near-exact ePCR."""
    spec = cfg["specificity"]
    pmin, pmax = int(spec["product_min"]), int(spec["product_max"])
    mm = int(spec.get("builtin_max_mismatches") or 0)
    tail = int(spec.get("builtin_require_3prime_exact") or 0)
    k = int(spec.get("kmer_prescreen_k") or 13)
    mer_index = None
    if spec.get("kmer_prescreen"):
        mer_index = kmer_counts(fasta, k=k, both_strands=True)
    results = []
    for rec in pairs:
        pid = rec.get("pair_ID") or rec.get("ID")
        fwd, rev = rec["forward_5to3"], rec["reverse_5to3"]
        hits = builtin_epcr_pair(fasta, fwd, rev, pmin, pmax, mm, tail)
        expected = (
            rec["chrom"],
            int(rec["amplicon_start_1based"]),
            int(rec["amplicon_end_1based"]),
        )
        loci = {(h["chrom"], int(h["ampStart"]), int(h["ampEnd"])) for h in hits}
        exact = expected in loci
        unique = len(loci) == 1 and exact
        fwd_seed = primer_3prime_kmer_hits(fwd, mer_index, k) if mer_index is not None else 0
        rev_seed = primer_3prime_kmer_hits(rev, mer_index, k) if mer_index is not None else 0
        if unique:
            reason = "none"
            status = "PASS"
        elif not exact:
            reason = "target_missing_or_mismatch"
            status = "FAIL"
        else:
            reason = "multiple_or_zero_amplicon_loci"
            status = "FAIL"
        item = dict(rec)
        item.update({
            "ID": rec.get("ID") or pid,
            "pair_ID": pid,
            "unique_loci": len(loci),
            "exact_target": int(exact),
            "forward_seed_hits": fwd_seed,
            "reverse_seed_hits": rev_seed,
            "specificity": status,
            "failure_reason": reason,
            "predicted_loci": ";".join(f"{c}:{s}-{e}" for c, s, e in sorted(loci)),
        })
        results.append(item)
    return results


def which_tool(name: str) -> Optional[str]:
    if not name:
        return None
    path = Path(name)
    if path.is_file() and os.access(path, os.X_OK):
        return str(path)
    found = shutil.which(name)
    return found


def resolve_specificity_method(cfg: dict) -> str:
    method = (cfg["specificity"].get("method") or "auto").lower()
    if method in {"skip", "none"}:
        return "skip"
    if method == "auto":
        if which_tool(cfg["specificity"].get("mfeprimer_exe") or "mfeprimer"):
            return "mfeprimer"
        return "builtin"
    return method


def write_slurm_script(path: Path, cfg: dict, n_groups: int, workdir: Path, script_path: Path) -> None:
    sl = cfg["slurm"]
    out = Path(cfg["project"]["output_dir"])
    logdir = out / "logs"
    job = sl.get("job_name") or "plant_ssr_spec"
    python = sl.get("python_exe") or "python3"
    max_par = int(sl.get("array_max_parallel") or 4)
    last = max(0, n_groups - 1)
    lines = [
        "#!/bin/bash",
        f"#SBATCH -J {job}",
        f"#SBATCH --cpus-per-task={int(sl.get('cpus') or 4)}",
        f"#SBATCH --mem={sl.get('mem') or '128G'}",
        f"#SBATCH -t {sl.get('time') or '12:00:00'}",
        f"#SBATCH -a 0-{last}%{max_par}",
        f"#SBATCH -o {logdir}/05_spec_%A_%a.out",
        f"#SBATCH -e {logdir}/05_spec_%A_%a.err",
    ]
    if sl.get("partition"):
        lines.insert(2, f"#SBATCH -p {sl['partition']}")
    if sl.get("account"):
        lines.insert(3, f"#SBATCH -A {sl['account']}")
    for extra in sl.get("extra_directives") or []:
        lines.append(str(extra))
    lines += [
        "set -euo pipefail",
        f"mkdir -p '{logdir}'",
        f"cd '{workdir}'",
        f"'{python}' -B '{script_path}' --config \"$PLANT_SSR_CONFIG\" --group-index \"$SLURM_ARRAY_TASK_ID\"",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    path.chmod(path.stat().st_mode | 0o111)


def run_mfeprimer_group(
    *,
    mfe: str,
    fasta_store,
    group: dict,
    pairs_tsv: Path,
    designed: dict,
    out_dir: Path,
    cfg: dict,
    tmp_root: Optional[Path] = None,
) -> Path:
    """Index one sequence group and query all primer pairs with MFEprimer spec."""
    spec = cfg["specificity"]
    out_dir.mkdir(parents=True, exist_ok=True)
    lines = [ln for ln in pairs_tsv.read_text(encoding="utf-8").splitlines() if ln.strip()]
    cpus = int(cfg["slurm"].get("cpus") or cfg["project"].get("threads") or 4)
    env = dict(os.environ, GOMAXPROCS=str(cpus))
    with tempfile.TemporaryDirectory(prefix=f"plant_ssr_{group['group_id']}_", dir=str(tmp_root) if tmp_root else None) as temp:
        temp = Path(temp)
        fa = temp / "group.fa"
        with fa.open("w", encoding="utf-8") as handle:
            for chrom in group["sequences"]:
                handle.write(">" + chrom + "\n")
                seq = fasta_store.fetch(chrom)
                for i in range(0, len(seq), 60):
                    handle.write(seq[i:i + 60] + "\n")
        index_cmd = [mfe, "index", "-i", str(fa), "-k", str(spec["k"]), "-c", str(cpus), "-m", "1", "-s", "500000"]
        with (out_dir / "index.stdout.log").open("w", encoding="utf-8") as log:
            subprocess.run(index_cmd, env=env, stdout=log, stderr=log, check=True)
        counts_path = out_dir / "group_counts.tsv"
        with counts_path.open("w", encoding="utf-8", newline="") as result:
            writer = csv.writer(result, delimiter="\t")
            writer.writerow(["pair_ID", "group", "unique_loci", "exact_target", "forward_seed_hits", "reverse_seed_hits"])
            batch_size = int(spec.get("batch_size") or 100)
            for offset in range(0, len(lines), batch_size):
                batch = lines[offset:offset + batch_size]
                pairfile, prefix = temp / "pairs.tsv", temp / "query"
                pairfile.write_text("\n".join(batch) + "\n", encoding="utf-8")
                ids = {line.split("\t")[0] for line in batch}
                cmd = [
                    mfe, "spec", "-i", str(pairfile), "-d", str(fa), "-o", str(prefix),
                    "-c", str(cpus), "--bind-amp-only", "-j",
                    "-s", str(spec["product_min"]), "-S", str(spec["product_max"]),
                    "-t", str(spec["min_binding_tm"]),
                    "--misMatch", str(spec["mismatch"]),
                    "--misStart", str(spec["mis_start"]),
                    "--misEnd", str(spec["mis_end"]),
                    "--mono", str(cfg["primers"]["salt_monovalent"]),
                    "--diva", str(cfg["primers"]["salt_divalent"]),
                    "--dntp", str(cfg["primers"]["dntp"]),
                    "--oligo", str(cfg["primers"]["dna_conc"]),
                    "-M", "1000",
                ]
                with (out_dir / "spec.log").open("a", encoding="utf-8") as log:
                    subprocess.run(cmd, env=env, stdout=log, stderr=log, check=True)
                loci = collections.defaultdict(set)
                target = set()
                product_path = Path(str(prefix) + ".spec.tsv")
                if product_path.exists():
                    with product_path.open(encoding="utf-8") as handle:
                        reader = csv.DictReader((line for line in handle if not line.startswith("#1-based")), delimiter="\t")
                        for hit in reader:
                            def base_id(name: str) -> str:
                                if name.endswith("_fp") or name.endswith("_rp"):
                                    return name[:-3]
                                return name.rsplit("_", 1)[0]
                            a, b = base_id(hit["fpName"]), base_id(hit["rpName"])
                            if a != b or a not in ids:
                                raise RuntimeError(f"MFEprimer 产物引物 ID 异常：{hit.get('fpName')} / {hit.get('rpName')}")
                            key = (hit["chrom"], int(hit["ampStart"]), int(hit["ampEnd"]))
                            loci[a].add(key)
                            rec = designed[a]
                            expected = (rec["chrom"], int(rec["amplicon_start_1based"]), int(rec["amplicon_end_1based"]))
                            if (key == expected and hit["fpName"] == a + "_fp" and hit["rpName"] == a + "_rp"
                                    and int(hit["ampSize"]) == int(rec["product_bp"])):
                                target.add(a)
                data = {}
                json_path = Path(str(prefix) + ".json")
                binds = collections.Counter()
                if json_path.exists():
                    data = json.loads(json_path.read_text(encoding="utf-8"))
                    for primer in data.get("PrimerList") or []:
                        name = primer.get("Seq", {}).get("ID", "")
                        # --misMatch variants are named id.1, id.2
                        if name.endswith(".1") or (len(name) > 2 and name[-2] == "." and name[-1].isdigit()):
                            import re as _re
                            name = _re.sub(r"\.\d+$", "", name)
                        binds[name] += int(primer.get("PBN") or 0) + int(primer.get("MBN") or 0)
                for line in batch:
                    name = line.split("\t")[0]
                    writer.writerow([
                        name, group["group_id"], len(loci[name]), int(name in target),
                        binds.get(name + "_fp", 0), binds.get(name + "_rp", 0),
                    ])
                result.flush()
        return counts_path


def merge_group_counts(group_dirs: list[Path], designed: list[dict]) -> list[dict]:
    by_id = {r.get("pair_ID") or r["ID"]: r for r in designed}
    counts = collections.defaultdict(lambda: dict(unique_loci=0, exact_target=0, forward_seed_hits=0, reverse_seed_hits=0, groups=[]))
    for folder in group_dirs:
        path = folder / "group_counts.tsv" if folder.is_dir() else folder
        if path.is_dir():
            path = path / "group_counts.tsv"
        with path.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rec = counts[row["pair_ID"]]
                rec["unique_loci"] += int(row["unique_loci"])
                rec["exact_target"] += int(row["exact_target"])
                rec["forward_seed_hits"] += int(row["forward_seed_hits"])
                rec["reverse_seed_hits"] += int(row["reverse_seed_hits"])
                rec["groups"].append(f"{row.get('group', path.parent.name)}:{row['unique_loci']}")
    merged = []
    for row in designed:
        pid = row.get("pair_ID") or row["ID"]
        rec = counts[pid]
        item = dict(row)
        item["ID"] = row.get("ID") or pid
        item["pair_ID"] = pid
        item["unique_loci"] = rec["unique_loci"]
        item["exact_target"] = rec["exact_target"]
        item["forward_seed_hits"] = rec["forward_seed_hits"]
        item["reverse_seed_hits"] = rec["reverse_seed_hits"]
        item["loci_per_group"] = ";".join(rec["groups"])
        if rec["unique_loci"] == 1 and rec["exact_target"] >= 1:
            item["specificity"] = "PASS"
            item["failure_reason"] = "none"
        elif rec["unique_loci"] != 1:
            item["specificity"] = "FAIL"
            item["failure_reason"] = "multiple_or_zero_amplicon_loci"
        else:
            item["specificity"] = "FAIL"
            item["failure_reason"] = "product_not_exact_target"
        merged.append(item)
    return merged
