"""I/O helpers: FASTA/GFF/BED/TSV, gzip, SHA-256, logging, CSV limits."""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import logging
import os
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Iterator, Optional, TextIO


def raise_csv_field_limit() -> None:
    """Avoid _csv.Error on long GFF/FASTA-derived rows (platform-safe)."""
    limit = sys.maxsize
    while True:
        try:
            csv.field_size_limit(limit)
            return
        except OverflowError:
            limit = int(limit / 2)
            if limit < 10_000_000:
                csv.field_size_limit(10_000_000)
                return


raise_csv_field_limit()


def setup_logging(log_path: Optional[Path] = None, level: int = logging.INFO) -> logging.Logger:
    logger = logging.getLogger("plant_ssr")
    logger.setLevel(level)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s", "%Y-%m-%d %H:%M:%S")
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(sh)
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(log_path, encoding="utf-8")
        fh.setFormatter(fmt)
        logger.addHandler(fh)
    logger.propagate = False
    return logger


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def is_gzip_path(path: Path) -> bool:
    name = path.name.lower()
    return name.endswith(".gz") or name.endswith(".bgz")


def open_text(path: Path, mode: str = "rt", encoding: str = "utf-8") -> TextIO:
    if "b" in mode:
        raise ValueError("open_text is for text mode")
    if is_gzip_path(path):
        return gzip.open(path, mode, encoding=encoding)  # type: ignore[return-value]
    return path.open(mode, encoding=encoding)


def read_json(path: Path) -> Any:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def write_json(path: Path, data: Any, *, exclusive: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(data, ensure_ascii=False, indent=2) + "\n"
    flags = os.O_WRONLY | os.O_CREAT | os.O_TRUNC
    if exclusive:
        flags |= os.O_EXCL
    fd = os.open(path, flags, 0o644)
    with os.fdopen(fd, "w", encoding="utf-8") as handle:
        handle.write(text)


def read_tsv(path: Path) -> list[dict]:
    raise_csv_field_limit()
    with open_text(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], fieldnames: Optional[Iterable[str]] = None, *, exclusive: bool = False) -> None:
    raise_csv_field_limit()
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows and not fieldnames:
        flags = os.O_WRONLY | os.O_CREAT | os.O_TRUNC
        if exclusive:
            flags |= os.O_EXCL
        fd = os.open(path, flags, 0o644)
        os.close(fd)
        return
    fields = list(fieldnames) if fieldnames is not None else list(rows[0].keys())
    flags = os.O_WRONLY | os.O_CREAT | os.O_TRUNC
    if exclusive:
        flags |= os.O_EXCL
    fd = os.open(path, flags, 0o644)
    with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fields})


def complete_marker(stage_dir: Path) -> Path:
    return stage_dir / "_COMPLETE.json"


def stage_is_complete(stage_dir: Path) -> bool:
    return complete_marker(stage_dir).is_file()


def write_complete(stage_dir: Path, payload: dict) -> None:
    write_json(complete_marker(stage_dir), payload)


def require_complete(stage_dir: Path, hint: str) -> None:
    if not stage_is_complete(stage_dir):
        raise SystemExit(f"缺少完成标记，请先成功运行上一阶段：{hint} ({complete_marker(stage_dir)})")


# ---------------------------------------------------------------------------
# FASTA index (samtools-compatible .fai) and random access
# ---------------------------------------------------------------------------

class FastaStore:
    """Random-access FASTA/FASTA.gz reader. Prefers an adjacent or sidecar .fai."""

    def __init__(self, fasta: Path, index_path: Optional[Path] = None):
        self.fasta = Path(fasta)
        self.index_path = Path(index_path) if index_path else Path(str(self.fasta) + ".fai")
        self.gzipped = is_gzip_path(self.fasta)
        self._index: dict[str, tuple[int, int, int, int]] = {}  # name -> (length, offset, linebases, linebytes)
        self._order: list[str] = []
        if self.gzipped:
            # Gzip has no efficient native random access; load sequences into memory.
            # Fine for small/test genomes; large gzip references should be decompressed first.
            self._memory = {}
            self._build_memory()
        else:
            self._memory = None
            if not self.index_path.is_file():
                self._write_fai(self.index_path)
            self._load_fai(self.index_path)

    def _build_memory(self) -> None:
        name = None
        chunks: list[str] = []
        length = 0
        with open_text(self.fasta) as handle:
            for line in handle:
                if line.startswith(">"):
                    if name is not None:
                        self._memory[name] = "".join(chunks)
                        self._order.append(name)
                        self._index[name] = (length, 0, 0, 0)
                    name = line[1:].split()[0]
                    chunks = []
                    length = 0
                else:
                    seq = line.strip()
                    chunks.append(seq)
                    length += len(seq)
            if name is not None:
                self._memory[name] = "".join(chunks)
                self._order.append(name)
                self._index[name] = (length, 0, 0, 0)

    def _write_fai(self, dest: Path) -> None:
        dest.parent.mkdir(parents=True, exist_ok=True)
        rows = []
        with self.fasta.open("rb") as handle:
            name = None
            length = 0
            offset = 0
            linebases = None
            linebytes = None
            pos = 0
            while True:
                line = handle.readline()
                if not line:
                    break
                if line.startswith(b">"):
                    if name is not None:
                        rows.append((name, length, offset, linebases or 0, linebytes or 0))
                    name = line[1:].split()[0].decode()
                    offset = handle.tell()
                    length = 0
                    linebases = None
                    linebytes = None
                    pos = handle.tell()
                    continue
                raw = line
                seq = raw.strip()
                if linebases is None and seq:
                    linebases = len(seq)
                    linebytes = len(raw)
                length += len(seq)
                pos = handle.tell()
            if name is not None:
                rows.append((name, length, offset, linebases or 0, linebytes or 0))
        with dest.open("w", encoding="utf-8") as out:
            for rec in rows:
                out.write("\t".join(str(x) for x in rec) + "\n")

    def _load_fai(self, path: Path) -> None:
        with path.open(encoding="utf-8") as handle:
            for line in handle:
                if not line.strip():
                    continue
                parts = line.split()
                name, length, offset, linebases, linebytes = parts[0], int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4])
                if name in self._index:
                    raise ValueError(f"FASTA 索引中有重复序列名：{name}")
                self._index[name] = (length, offset, linebases, linebytes)
                self._order.append(name)

    @property
    def names(self) -> list[str]:
        return list(self._order)

    def length(self, name: str) -> int:
        return self._index[name][0]

    def lengths(self) -> dict[str, int]:
        return {n: self._index[n][0] for n in self._order}

    def __contains__(self, name: str) -> bool:
        return name in self._index

    def fetch(self, name: str, start0: int = 0, end0: Optional[int] = None) -> str:
        """Return subsequence in original case; 0-based half-open."""
        if name not in self._index:
            raise KeyError(name)
        length = self._index[name][0]
        if end0 is None or end0 > length:
            end0 = length
        if start0 < 0:
            start0 = 0
        if start0 >= end0:
            return ""
        if self._memory is not None:
            return self._memory[name][start0:end0]
        return self._fetch_indexed(name, start0, end0)

    def fetch_upper(self, name: str, start0: int = 0, end0: Optional[int] = None) -> str:
        return self.fetch(name, start0, end0).upper()

    def _fetch_indexed(self, name: str, start0: int, end0: int) -> str:
        length, offset, linebases, linebytes = self._index[name]
        if linebases <= 0 or linebytes <= 0:
            raise ValueError(f"无效的 FAI 行宽：{name}")
        start_line, start_col = divmod(start0, linebases)
        end_line, end_col = divmod(end0 - 1, linebases)
        start_off = offset + start_line * linebytes + start_col
        # Read a generous byte window and strip newlines.
        n_bases = end0 - start0
        # worst case: every base followed by newline already accounted in linebytes
        n_lines = end_line - start_line + 1
        n_bytes = n_lines * linebytes
        with self.fasta.open("rb") as handle:
            handle.seek(start_off)
            raw = handle.read(n_bytes)
        seq = raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii", "replace")
        return seq[:n_bases]

    def close(self) -> None:
        return

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
        return False


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    """Yield (name, sequence) keeping original case."""
    name = None
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            yield name, "".join(chunks)


def ensure_fasta_store(fasta: Path, sidecar_index: Path) -> FastaStore:
    """Open FASTA; write a sidecar .fai in the output tree if the adjacent one is missing/unwritable."""
    fasta = Path(fasta)
    if is_gzip_path(fasta):
        return FastaStore(fasta)
    adjacent = Path(str(fasta) + ".fai")
    if adjacent.is_file():
        return FastaStore(fasta, adjacent)
    sidecar_index.parent.mkdir(parents=True, exist_ok=True)
    return FastaStore(fasta, sidecar_index)


# ---------------------------------------------------------------------------
# Intervals, BED, GFF/GTF
# ---------------------------------------------------------------------------

def merge_intervals(spans: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not spans:
        return []
    spans = sorted(spans)
    out = [spans[0]]
    for start, end in spans[1:]:
        if start <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], end))
        else:
            out.append((start, end))
    return out


def load_bed(path: Optional[Path]) -> dict[str, list[tuple[int, int]]]:
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    if path is None:
        return intervals
    path = Path(path)
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            intervals[parts[0]].append((int(parts[1]), int(parts[2])))
    return {c: merge_intervals(v) for c, v in intervals.items()}


_GTF_ATTR = re.compile(r'(\w+)\s+"([^"]*)"')


def _gff_type(feature: str, attrs: str) -> str:
    return feature


def parse_gff_attributes(raw: str, gtf: bool = False) -> dict[str, str]:
    out = {}
    if gtf or (' "' in raw and "=" not in raw.split(";")[0]):
        for key, val in _GTF_ATTR.findall(raw):
            out[key] = val
        return out
    for item in raw.strip().strip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, val = item.split("=", 1)
            out[key.strip()] = val.strip().strip('"')
        elif " " in item:
            key, val = item.split(" ", 1)
            out[key.strip()] = val.strip().strip('"')
    return out


def load_gene_intervals(
    path: Path,
    gene_features: list[str],
    fallback_features: list[str],
    lengths: Optional[dict[str, int]] = None,
    strict: bool = False,
) -> tuple[dict[str, list[tuple[int, int]]], dict[str, Any]]:
    """Parse GFF3/GTF (optionally .gz) into 0-based half-open gene intervals."""
    path = Path(path)
    is_gtf = path.name.lower().endswith((".gtf", ".gtf.gz"))
    wanted = {x.lower() for x in gene_features}
    fallback = {x.lower() for x in fallback_features}
    primary: dict[str, list[tuple[int, int]]] = defaultdict(list)
    secondary: dict[str, list[tuple[int, int]]] = defaultdict(list)
    counts: dict[str, int] = defaultdict(int)
    skipped = 0
    bad = 0
    with open_text(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                bad += 1
                if strict:
                    raise ValueError(f"{path}:{line_no} 列数不足")
                continue
            if len(parts) < 9:
                # still try if we have seq, source, type, start, end
                feat = parts[2] if len(parts) > 2 else ""
            else:
                feat = parts[2]
            try:
                start = int(parts[3])
                end = int(parts[4])
            except (ValueError, IndexError):
                bad += 1
                if strict:
                    raise ValueError(f"{path}:{line_no} 坐标无法解析")
                continue
            chrom = parts[0]
            if start <= 0 or end < start:
                bad += 1
                if strict:
                    raise ValueError(f"{path}:{line_no} 非法坐标 {start}-{end}")
                continue
            if lengths is not None and chrom in lengths and end > lengths[chrom]:
                bad += 1
                if strict:
                    raise ValueError(f"{path}:{line_no} 坐标越界 {chrom}:{start}-{end}")
                skipped += 1
                continue
            counts[feat] += 1
            interval = (start - 1, end)
            key = feat.lower()
            if key in wanted:
                primary[chrom].append(interval)
            elif key in fallback:
                secondary[chrom].append(interval)
    used_fallback = not any(primary.values())
    chosen = secondary if used_fallback else primary
    source_features = fallback_features if used_fallback else gene_features
    merged = {c: merge_intervals(v) for c, v in chosen.items()}
    meta = {
        "path": str(path),
        "format": "gtf" if is_gtf else "gff3",
        "feature_counts": dict(counts),
        "used_fallback_features": used_fallback,
        "features_used": source_features,
        "n_intervals": sum(len(v) for v in merged.values()),
        "n_sequences_with_genes": len(merged),
        "n_bad_lines": bad,
        "n_out_of_range_skipped": skipped,
    }
    return merged, meta


def load_te_intervals(
    path: Path,
    fmt: str = "auto",
    lengths: Optional[dict[str, int]] = None,
) -> tuple[dict[str, list[tuple[int, int]]], dict[str, Any]]:
    path = Path(path)
    name = path.name.lower()
    if fmt == "auto":
        if any(name.endswith(s) for s in (".bed", ".bed.gz")):
            fmt = "bed"
        else:
            fmt = "gff"
    if fmt == "bed":
        intervals = load_bed(path)
        meta = {"path": str(path), "format": "bed", "n_intervals": sum(len(v) for v in intervals.values())}
        return intervals, meta
    te_types = {
        "transposable_element", "transposable_element_gene", "repeat_region",
        "dispersed_repeat", "similarity", "match", "mobile_element",
        "retrotransposon", "ltr_retrotransposon", "dna_transposon",
        "helitron", "tandem_repeat", "low_complexity_region",
    }
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    counts: dict[str, int] = defaultdict(int)
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            feat = parts[2] if len(parts) > 2 else "region"
            try:
                start, end = int(parts[3]), int(parts[4])
            except ValueError:
                continue
            if start <= 0 or end < start:
                continue
            counts[feat] += 1
            # Keep almost all features in an EDTA/RepeatMasker GFF; skip obvious gene models.
            if feat.lower() in {"gene", "mrna", "exon", "cds", "five_prime_utr", "three_prime_utr", "transcript"}:
                continue
            if lengths is not None and parts[0] in lengths and end > lengths[parts[0]]:
                continue
            intervals[parts[0]].append((start - 1, end))
    merged = {c: merge_intervals(v) for c, v in intervals.items()}
    meta = {"path": str(path), "format": "gff", "feature_counts": dict(counts), "n_intervals": sum(len(v) for v in merged.values())}
    return merged, meta


def write_bed(path: Path, intervals: dict[str, list[tuple[int, int]]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for chrom in intervals:
            for start, end in intervals[chrom]:
                handle.write(f"{chrom}\t{start}\t{end}\n")


def interval_overlaps(sorted_intervals: list[tuple[int, int]], start0: int, end0: int) -> bool:
    """True if [start0, end0) overlaps any merged, sorted interval."""
    if not sorted_intervals or start0 >= end0:
        return False
    lo, hi = 0, len(sorted_intervals)
    while lo < hi:
        mid = (lo + hi) // 2
        if sorted_intervals[mid][1] <= start0:
            lo = mid + 1
        else:
            hi = mid
    i = lo
    while i < len(sorted_intervals) and sorted_intervals[i][0] < end0:
        a, b = sorted_intervals[i]
        if b > start0 and a < end0:
            return True
        i += 1
    return False


def overlap_bp(sorted_intervals: list[tuple[int, int]], start0: int, end0: int) -> int:
    if not sorted_intervals or start0 >= end0:
        return 0
    lo, hi = 0, len(sorted_intervals)
    while lo < hi:
        mid = (lo + hi) // 2
        if sorted_intervals[mid][1] <= start0:
            lo = mid + 1
        else:
            hi = mid
    total = 0
    i = lo
    while i < len(sorted_intervals) and sorted_intervals[i][0] < end0:
        a, b = sorted_intervals[i]
        left, right = max(a, start0), min(b, end0)
        if right > left:
            total += right - left
        i += 1
    return total
