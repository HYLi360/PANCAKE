#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Common data contracts shared by upper modules (ARCHITECTURE §2.0)."""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass, field
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from . import __version__

COORDINATE_BP = "bp"  # 0-based half-open
COORDINATE_ORDER = "gene_order"  # 1-based inclusive

STATUS_PRESENT = "present"
STATUS_PARTIAL = "partial"
STATUS_ABSENT = "absent"
STATUS_UNKNOWN = "unknown"  # unobserved: no data, gap, or not covered


@dataclass(frozen=True)
class EvidenceRef:
    """Provenance pointer for one derived record."""

    source: str
    block_id: str
    genome_a: str = ""
    genome_b: str = ""
    n_anchors: int = 0
    direction: str = ""
    statistic: str = ""


@dataclass(frozen=True, order=True)
class MarkerEnd:
    """A directed gene or segment extremity: ``head`` or ``tail``."""

    gene: str
    end: str  # "h" | "t"

    def __post_init__(self) -> None:
        if self.end not in ("h", "t"):
            raise ValueError(f"marker end must be 'h' or 't', got {self.end!r}")

    def flip(self) -> "MarkerEnd":
        return MarkerEnd(self.gene, "t" if self.end == "h" else "h")

    @staticmethod
    def parse(text: str) -> "MarkerEnd":
        gene, sep, end = text.rpartition(":")
        if not sep or end not in ("h", "t"):
            raise ValueError(f"marker end must be GENE:h|t, got {text!r}")
        return MarkerEnd(gene, end)

    def __str__(self) -> str:
        return f"{self.gene}:{self.end}"


@dataclass(frozen=True)
class AdjacencyRecord:
    """One observed adjacency between two directed marker ends."""

    genome: str
    chromosome: str
    left: MarkerEnd | None
    right: MarkerEnd | None
    coordinate_system: str = COORDINATE_ORDER


@dataclass
class BlockRecord:
    """A normalized pairwise collinearity block with content-derived block_id."""

    block_id: str
    genome1: str
    genome2: str
    chr1: str
    chr2: str
    direction: str
    anchors: list[tuple[str, str]] = field(default_factory=list)
    evidence: EvidenceRef | None = None
    source_index: int = 0

    @property
    def n_anchors(self) -> int:
        return len(self.anchors)


def read_coll_block_records(path: str | Path, genome1: str, genome2: str) -> list[BlockRecord]:
    """Parse a .coll file into :class:`BlockRecord` objects."""
    records: list[BlockRecord] = []
    current: BlockRecord | None = None
    src_name = f"coll:{Path(path).name}"
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith("#"):
                if line.startswith("# Alignment"):
                    idx = int(line.split()[2].rstrip(":"))
                    pair, direction = line.split()[-2:]
                    chr1, chr2 = pair.split("&", 1)
                    current = BlockRecord(
                        "", genome1, genome2, chr1, chr2, direction,
                        evidence=EvidenceRef(src_name, f"A{idx}", genome1, genome2, direction=direction),
                        source_index=idx,
                    )
                    records.append(current)
                continue
            fields = line.split("\t")
            if len(fields) >= 4 and current is not None:
                current.anchors.append((fields[0], fields[2]))
    for b in records:
        if not b.anchors:
            continue
        if canonical_pair(b.genome1, b.genome2) == (b.genome1, b.genome2):
            genomes, chroms, anchors = (b.genome1, b.genome2), (b.chr1, b.chr2), b.anchors
        else:
            genomes, chroms, anchors = (b.genome2, b.genome1), (b.chr2, b.chr1), [(g2, g1) for g1, g2 in b.anchors]
        payload = json.dumps({"genomes": genomes, "chromosomes": chroms, "direction": b.direction, "anchors": sorted(anchors)}, ensure_ascii=False, separators=(",", ":"))
        b.block_id = f"{genomes[0]}:{genomes[1]}:{hashlib.sha256(payload.encode('utf-8')).hexdigest()[:16]}"
    return [b for b in records if b.anchors]


@dataclass
class SegmentRecord:
    """One contiguous family-assigned region of an extant locus."""

    segment_id: str
    family_id: str
    copy_id: str
    genome: str
    chromosome: str
    start_order: int
    end_order: int
    n_genes: int
    orientation: str
    coordinate_system: str = COORDINATE_ORDER
    status: str = STATUS_PRESENT
    evidence: list[EvidenceRef] = field(default_factory=list)
    gene_ids: list[str] = field(default_factory=list)


def canonical_pair(a: str, b: str) -> tuple[str, str]:
    return (a, b) if a <= b else (b, a)


def reverse_chain(chain: list[tuple[str, str]]) -> list[tuple[str, str]]:
    return [(gene, "+" if o == "-" else "-") for gene, o in reversed(chain)]


def chains_equal_modulo_inversion(a: list[tuple[str, str]], b: list[tuple[str, str]]) -> bool:
    return a == b or reverse_chain(a) == b


def locus_key(genome: str, chromosome: str) -> str:
    return f"({genome},{chromosome})"


def parse_locus_key(key: str) -> tuple[str, str]:
    body = key.strip()
    if not (body.startswith("(") and body.endswith(")")):
        raise ValueError(f"locus key must be '(genome,chr)', got {key!r}")
    g, c = body[1:-1].split(",", 1)
    return g.strip(), c.strip()


def adjusted_rand_index(labels_true: list, labels_pred: list) -> float:
    """Adjusted Rand index over paired label lists."""
    if len(labels_true) != len(labels_pred):
        raise ValueError("label lists must be paired")
    n = len(labels_true)
    if n < 2:
        return 1.0
    pt, pp, cont = Counter(labels_true), Counter(labels_pred), Counter(zip(labels_true, labels_pred))
    comb = lambda x: x * (x - 1) / 2  # noqa: E731
    sc, st, sp, tot = sum(comb(c) for c in cont.values()), sum(comb(c) for c in pt.values()), sum(comb(c) for c in pp.values()), comb(n)
    exp = st * sp / tot
    denom = (st + sp) / 2 - exp
    return 1.0 if denom == 0 else (sc - exp) / denom


MANIFEST_SCHEMA_VERSION = 2


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _find_git_root(start: Path) -> Path | None:
    seen: set[Path] = set()
    for cand in (start, *start.parents, Path(__file__).resolve().parent, *Path(__file__).resolve().parents):
        try:
            res = cand.resolve()
        except OSError:
            continue
        if res not in seen:
            seen.add(res)
            if (res / ".git").exists():
                return res
    return None


def _git_provenance(start: Path) -> dict:
    root = _find_git_root(start)
    if root is None:
        return {"root": None, "commit": None, "dirty": None, "diff_sha256": None}
    try:
        rev = subprocess.run(["git", "-C", str(root), "rev-parse", "--verify", "HEAD"], capture_output=True, text=True, check=False)
        commit = rev.stdout.strip() if rev.returncode == 0 and rev.stdout.strip() else None
        dirty = bool(subprocess.run(["git", "-C", str(root), "status", "--porcelain", "--untracked-files=no"], capture_output=True, text=True, check=False).stdout.strip())
        diff_sha = (
            hashlib.sha256(subprocess.run(["git", "-C", str(root), "diff", "--binary", "HEAD"], capture_output=True, check=False).stdout).hexdigest()
            if dirty and commit is not None else None
        )
    except OSError:
        return {"root": str(root), "commit": None, "dirty": None, "diff_sha256": None}
    return {"root": str(root), "commit": commit, "dirty": dirty, "diff_sha256": diff_sha}


def _runtime_provenance() -> dict:
    deps = {}
    for name in ("numpy", "pandas", "polars", "scipy", "matplotlib", "rich"):
        try:
            deps[name] = version(name)
        except PackageNotFoundError:
            pass
    return {"python": platform.python_version(), "implementation": platform.python_implementation(), "platform": platform.platform(), "dependencies": deps}


def _seed_provenance(params: object) -> dict:
    seeds: dict[str, object] = {}

    def walk(prefix: str, val: object) -> None:
        if isinstance(val, dict):
            for k, v in val.items():
                walk(f"{prefix}.{k}" if prefix else str(k), v)
        elif "seed" in prefix.lower():
            seeds[prefix] = val

    walk("", params)
    return seeds


def _output_record(path: str | Path) -> dict:
    target = Path(path)
    if not target.is_file():
        return {"path": str(target), "exists": False}
    suf = target.suffix.lower()
    rec: dict = {"path": str(target), "exists": True, "bytes": target.stat().st_size, "sha256": sha256_file(target), "format": suf.lstrip(".") or "text"}
    if suf in {".tsv", ".bed"}:
        with target.open("r", encoding="utf-8", errors="replace") as fh:
            lines = fh.readlines()
        header = lines[0].rstrip("\r\n") if lines else ""
        has_hdr = (bool(header) and not header.startswith("#")) if suf == ".tsv" else (header.split("\t", 1)[0].lower() in {"chr", "chrom", "chromosome"} if header else False)
        if has_hdr:
            rec["columns"], rec["rows"] = header.split("\t"), max(len(lines) - 1, 0)
        else:
            rec["rows"] = len(lines)
    elif suf in {".json", ".jsonl"}:
        try:
            payload = json.loads(target.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            pass
        else:
            if isinstance(payload, list):
                rec["records"] = len(payload)
            elif isinstance(payload, dict):
                rec["keys"] = len(payload)
    elif suf not in {".png", ".jpg", ".jpeg", ".pdf", ".svg", ".zip", ".gz"}:
        with target.open("r", encoding="utf-8", errors="replace") as fh:
            rec["lines"] = sum(1 for _ in fh)
    return rec


def write_run_manifest(
    path: str | Path,
    *,
    command: str,
    params: dict,
    inputs: list[str | Path],
    outputs: list[str | Path],
    extra: dict | None = None,
    status: str = "ok",
    argv: list[str] | None = None,
) -> None:
    """Write a run manifest (§0.6) with content-derived run_id and digests."""
    in_recs = [{"path": str(Path(p)), "sha256": sha256_file(p), "bytes": Path(p).stat().st_size, "format": Path(p).suffix.lower().lstrip(".") or "text"} for p in inputs]
    git = _git_provenance(Path(path).resolve().parent)
    mat = {"schema_version": MANIFEST_SCHEMA_VERSION, "command": command, "parameters": params, "inputs": [r["sha256"] for r in in_recs], "code": {"commit": git["commit"], "dirty": git["dirty"], "diff_sha256": git["diff_sha256"]}}
    run_id = hashlib.sha256(json.dumps(mat, sort_keys=True, separators=(",", ":"), default=str).encode("utf-8")).hexdigest()
    manifest = {
        "schema_version": MANIFEST_SCHEMA_VERSION, "run_id": run_id,
        "created_at": datetime.now(timezone.utc).isoformat(), "pancake_version": __version__,
        "status": status, "command": command, "argv": list(sys.argv) if argv is None else list(argv),
        "cwd": str(Path.cwd()), "git": git, "runtime": _runtime_provenance(),
        "parameters": params, "seeds": _seed_provenance(params),
        "inputs": in_recs, "outputs": [str(p) for p in outputs],
        "output_files": [_output_record(p) for p in outputs], "deterministic": True,
    }
    if extra:
        manifest["extra"] = extra
    Path(path).write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _scalar(val: object) -> str:
    if val is None:
        return "none"
    if isinstance(val, bool):
        return "true" if val else "false"
    return val.replace("\r", "\\r").replace("\n", "\\n") if isinstance(val, str) else str(val)


def _render_entry(prefix: str, key: str, value: object, indent: int, lines: list[str]) -> None:
    if isinstance(value, dict):
        if not value:
            lines.append(f"{prefix}{key}: (none)")
        else:
            lines.append(f"{prefix}{key}:")
            pad = "  " * (indent + 1)
            for k, v in value.items():
                _render_entry(pad, k, v, indent + 1, lines)
    elif isinstance(value, list):
        if not value:
            lines.append(f"{prefix}{key}: (none)")
        elif key == "outputs" and all(isinstance(x, str) for x in value):
            lines.append(f"{prefix}{key}:")
            lines.extend(f"{prefix}  - {_scalar(x)}" for x in value)
        elif all(isinstance(x, dict) for x in value):
            lines.append(f"{prefix}{key}:")
            pad = "  " * (indent + 1)
            pref = ("path", "exists", "sha256", "bytes", "format", "rows", "columns", "records", "keys", "lines")
            for item in value:
                ordered = [k for k in pref if k in item] + [k for k in item if k not in pref]
                for i, k in enumerate(ordered):
                    _render_entry(f"{pad}- " if i == 0 else f"{pad}  ", k, item[k], indent + 1, lines)
        else:
            lines.append(f"{prefix}{key}: " + ", ".join(_scalar(x) for x in value))
    else:
        lines.append(f"{prefix}{key}: {_scalar(value)}")


_MANIFEST_ORDER = (
    "schema_version", "run_id", "created_at", "pancake_version", "status", "command",
    "argv", "cwd", "git", "runtime", "parameters", "seeds", "inputs", "outputs",
    "output_files", "deterministic", "extra",
)


def format_run_manifest(manifest: dict) -> str:
    """Return a plain-text, brace-free rendering of a run manifest."""
    lines = ["PANCAKE run manifest"]
    keys = [k for k in _MANIFEST_ORDER if k in manifest] + sorted(set(manifest) - set(_MANIFEST_ORDER))
    for k in keys:
        _render_entry("", k, manifest[k], 0, lines)
    return "\n".join(lines)


def _iter_manifest_output_records(manifest: dict) -> list[tuple[str, dict]]:
    """Collect deduplicated output file records from ``output_files`` and dict-valued ``outputs``."""
    seen: set[str] = set()
    records: list[tuple[str, dict]] = []
    for section in ("output_files", "outputs"):
        raw = manifest.get(section, [])
        if not isinstance(raw, list):
            continue
        for rec in raw:
            if not isinstance(rec, dict):
                continue
            path = rec.get("path")
            if not path or path in seen:
                continue
            seen.add(str(path))
            records.append((section, rec))
    return records


def count_verified_manifest_records(manifest: dict) -> tuple[int, int]:
    """Return ``(n_checked_inputs, n_checked_outputs)`` with recorded SHA-256 digests."""
    n_inputs = sum(
        1
        for rec in (manifest.get("inputs") or [])
        if isinstance(rec, dict) and rec.get("path") and rec.get("sha256")
    )
    n_outputs = sum(
        1
        for _sec, rec in _iter_manifest_output_records(manifest)
        if rec.get("sha256")
    )
    return n_inputs, n_outputs


def verify_run_manifest(
    manifest: dict,
    *,
    base_dir: str | Path | None = None,
) -> list[str]:
    """Return digest problems for recorded input/output files, if any.

    Verifies ``inputs``, ``output_files``, and dict-valued ``outputs`` records
    (used by ``multigenome`` manifests). Relative paths are resolved against
    ``base_dir`` when supplied (typically the manifest's parent directory).
    """
    issues: list[str] = []
    base = Path(base_dir) if base_dir is not None else None

    def _resolve(raw_path: str) -> Path:
        target = Path(raw_path)
        if not target.is_absolute() and base is not None:
            return base / target
        return target

    for rec in manifest.get("inputs", []):
        if not isinstance(rec, dict):
            continue
        path, expected = rec.get("path"), rec.get("sha256")
        if not path or not expected:
            continue
        target = _resolve(str(path))
        if not target.is_file():
            issues.append(f"inputs: missing {path}")
        elif sha256_file(target) != expected:
            issues.append(f"inputs: sha256 mismatch {path}")

    for section, rec in _iter_manifest_output_records(manifest):
        path, expected = rec.get("path"), rec.get("sha256")
        if not path:
            continue
        if rec.get("exists") is False:
            issues.append(f"{section}: recorded missing {path}")
            continue
        if not expected:
            continue
        target = _resolve(str(path))
        if not target.is_file():
            issues.append(f"{section}: missing {path}")
        elif sha256_file(target) != expected:
            issues.append(f"{section}: sha256 mismatch {path}")
    return issues
