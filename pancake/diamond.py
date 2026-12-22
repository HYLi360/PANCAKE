#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Fast Arch-A target-batched 4-column streaming DIAMOND runner (ARCHITECTURE §2.1).

Implements the empirically verified PANCAKE protein homology search engine:

1. **Arch-A Target-Batched Execution**: groups an arbitrary explicit pair list
   ``[(A, B), ...]`` (e.g. from :mod:`pancake.multigenome.pairing`) by target
   genome so each target ``.dmnd`` database is loaded and indexed once per
   batch rather than ``O(N^2)`` times, with zero distant-outgroup top-k
   starvation and bounded per-process memory.
2. **LPT Load Balancing**: orders target batches in descending order of total
   query protein count (Longest Processing Time first) and packs them across
   ``workers × threads_per_worker``.
3. **Lossless 4-Column Score-Only Streaming Demux**: invokes ``diamond blastp``
   with ``-f 6 qseqid sseqid evalue bitscore --index-chunks 1
   --comp-based-stats 0 --no-self-hits`` to bypass Smith-Waterman CIGAR
   backtracking (~1.92× lossless speedup), streaming stdout directly into
   atomic 12-column ``{A}__{B}.tsv`` files with 8 padded placeholder columns
   consumed identically by frozen :func:`pancake.coll.io.blast_from_tsv`.
4. **Anti-Pattern Guardrails**: explicitly rejects ``--iterate`` (breaks WGD /
   multi-copy paralogs), ``--masking none`` (+52% slower and lower recall),
   ``--top`` (starves distant outgroups), and ``--faster`` on WGD panels.
"""

from __future__ import annotations

import gzip
import json
import logging
import os
import shutil
import subprocess
import tempfile
import threading
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable, Mapping

from pancake.contracts import sha256_file
from pancake.multigenome.pairing import canonical_pair
from pancake.runtime import resolve_threads

logger = logging.getLogger(__name__)

CACHE_MANIFEST_FILENAME = ".diamond_cache_manifest.json"
_CACHE_MANIFEST_SCHEMA_VERSION = 1
_DIAMOND_VERSION_CACHE: dict[tuple[str, int | None], str] = {}

DIAMOND_PRESETS: dict[str, tuple[str, ...]] = {
    "fast": ("--fast",),
    "mid-sensitive": ("--mid-sensitive",),
    "sensitive": ("--sensitive",),
}

FOUR_COL_OUTFMT: tuple[str, ...] = ("qseqid", "sseqid", "evalue", "bitscore")
TWELVE_COL_OUTFMT: tuple[str, ...] = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
)
_EIGHT_ZERO_PAD = "\t0\t0\t0\t0\t0\t0\t0\t0"
_VALID_ORIENTATIONS = ("target", "upper_tri", "balanced")


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def count_fasta_sequences(fasta_path: str | Path) -> int:
    """Count FASTA sequence records (``>`` headers) in a plain or gzipped file."""
    path = Path(fasta_path)
    if not path.is_file():
        raise FileNotFoundError(f"protein FASTA not found: {path}")
    count = 0
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                count += 1
    return count


def resolve_tmpdir(tmpdir: str | Path | None = None) -> Path:
    """Select an explicit temporary directory or the platform default."""
    if tmpdir is not None:
        chosen = Path(tmpdir)
        chosen.mkdir(parents=True, exist_ok=True)
        return chosen
    return Path(tempfile.gettempdir())


def validate_diamond_flags(
    extra_args: Iterable[str],
    *,
    has_wgd: bool = False,
) -> tuple[str, ...]:
    """Validate optional extra DIAMOND CLI flags and reject verified anti-patterns.

    Rejected anti-patterns:

    * ``--iterate``: exits after the first ``--faster`` hit, collapsing ancient
      WGD and multi-copy paralog sensitivity (``Oryza`` ρ-WGD drops to 39%).
    * ``--masking none`` / ``--masking 0``: disables tantan masking, causing a
      +52% runtime regression and lower synteny recall.
    * ``--top``: causes severe distant-outgroup top-k starvation on pooled or
      multi-species searches.
    * ``--faster``: collapses deep outgroups and ancient WGD panels (e.g.
      ``Poales`` 0 CARs).
    * ``-f`` / ``--outfmt``: managed internally by the 4-col streaming demuxer.
    """
    tokens = tuple(str(arg) for arg in extra_args)
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        lower = tok.lower()

        if lower == "--iterate" or lower.startswith("--iterate="):
            raise ValueError(
                "DIAMOND '--iterate' is forbidden in PANCAKE: it drops multi-copy "
                "and WGD paralogs after the first fast hit (destroying ancient WGD "
                "self-collinearity). Use preset='mid-sensitive' or 'fast' instead."
            )

        if lower == "--top" or lower.startswith("--top="):
            raise ValueError(
                "DIAMOND '--top' is forbidden in PANCAKE: it causes severe "
                "distant-outgroup starvation across multi-species searches. Use "
                "max_target_seqs (-k) with Arch-A target batching instead."
            )

        if lower.startswith("--masking="):
            val = lower.split("=", 1)[1].strip()
            if val in ("none", "0", "false"):
                raise ValueError(
                    "DIAMOND '--masking none' is forbidden in PANCAKE: disabling "
                    "tantan masking slows search by ~52% and lowers synteny recall."
                )
        elif lower == "--masking":
            nxt = tokens[i + 1].lower().strip() if i + 1 < len(tokens) else ""
            if nxt in ("none", "0", "false"):
                raise ValueError(
                    "DIAMOND '--masking none' is forbidden in PANCAKE: disabling "
                    "tantan masking slows search by ~52% and lowers synteny recall."
                )

        if lower == "--faster":
            msg = (
                "DIAMOND '--faster' is rejected in PANCAKE: it collapses deep "
                "outgroup nodes and ancient WGD anchors (e.g. Poales CAR=0)."
            )
            if has_wgd:
                msg += " Use preset='mid-sensitive' (or 'fast' with -k 10) for WGD panels."
            raise ValueError(msg)

        if lower in ("-f", "--outfmt") or lower.startswith("--outfmt="):
            raise ValueError(
                "DIAMOND '-f/--outfmt' is managed by the PANCAKE streaming demuxer; "
                "set minimal_outfmt=True/False on DiamondConfig instead."
            )

        i += 1
    return tokens


@dataclass(frozen=True)
class DiamondConfig:
    """Configuration for the Arch-A balanced target-batched DIAMOND runner."""

    preset: str = "fast"
    max_target_seqs: int | None = None
    has_wgd: bool = False
    wgd_genomes: tuple[str, ...] = ()
    evalue: float = 1e-5
    index_chunks: int = 1
    comp_based_stats: int = 0
    no_self_hits: bool = True
    minimal_outfmt: bool = True
    orientation: str = "target"
    threads: int | None = None
    workers: int | None = None
    threads_per_worker: int | None = None
    tmpdir: str | Path | None = None
    overwrite: bool = False
    keep_temp: bool = False
    diamond_bin: str = "diamond"
    extra_args: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if self.preset not in DIAMOND_PRESETS:
            raise ValueError(
                f"unknown DIAMOND preset {self.preset!r}; expected one of "
                f"{tuple(DIAMOND_PRESETS)}"
            )
        if self.max_target_seqs is not None and self.max_target_seqs < 1:
            raise ValueError(f"max_target_seqs must be >= 1, got {self.max_target_seqs}")
        if self.evalue <= 0.0:
            raise ValueError(f"evalue must be > 0, got {self.evalue}")
        if self.index_chunks < 1:
            raise ValueError(f"index_chunks must be >= 1, got {self.index_chunks}")
        if self.comp_based_stats not in (0, 1, 2, 3, 4):
            raise ValueError(
                f"comp_based_stats must be in 0..4, got {self.comp_based_stats}"
            )
        if self.orientation not in _VALID_ORIENTATIONS:
            raise ValueError(
                f"unknown orientation {self.orientation!r}; expected one of "
                f"{_VALID_ORIENTATIONS}"
            )
        if self.workers is not None and self.workers < 1:
            raise ValueError(f"workers must be >= 1, got {self.workers}")
        if self.threads_per_worker is not None and self.threads_per_worker < 1:
            raise ValueError(
                f"threads_per_worker must be >= 1, got {self.threads_per_worker}"
            )
        wgd_tuple = tuple(sorted({str(g) for g in self.wgd_genomes}))
        object.__setattr__(self, "wgd_genomes", wgd_tuple)
        validated_extra = validate_diamond_flags(
            self.extra_args,
            has_wgd=self.has_wgd or bool(wgd_tuple),
        )
        object.__setattr__(self, "extra_args", validated_extra)

    def resolve_max_target_seqs(
        self,
        *,
        target: str | None = None,
        queries: Iterable[str] = (),
    ) -> int:
        """Resolve effective ``-k`` for a batch, auto-upgrading WGD batches to 10."""
        if self.max_target_seqs is not None:
            return int(self.max_target_seqs)
        if self.preset in ("mid-sensitive", "sensitive"):
            return 10
        if self.has_wgd:
            return 10
        if self.wgd_genomes:
            wgd_set = set(self.wgd_genomes)
            if (target is not None and target in wgd_set) or any(
                q in wgd_set for q in queries
            ):
                return 10
        return 5

    def resolve_worker_layout(self, n_batches: int) -> tuple[int, int]:
        """Resolve ``(workers, threads_per_worker)`` from total thread budget."""
        total = resolve_threads(self.threads)
        if n_batches <= 0:
            return 1, total
        if self.workers is not None and self.threads_per_worker is not None:
            return min(self.workers, n_batches), self.threads_per_worker
        if self.workers is not None:
            eff_workers = min(self.workers, n_batches)
            per_t = max(1, total // eff_workers)
            return eff_workers, per_t
        if self.threads_per_worker is not None:
            eff_workers = min(n_batches, max(1, total // self.threads_per_worker))
            return eff_workers, self.threads_per_worker
        # Default: ~4 threads per worker (e.g. 16t -> 4w x 4t; 1 batch -> 1w x total)
        auto_workers = min(n_batches, max(1, total // 4))
        per_t = max(1, total // auto_workers)
        return auto_workers, per_t


@dataclass(frozen=True)
class TargetBatch:
    """One Arch-A target-batched ``diamond blastp`` job."""

    target: str
    queries: tuple[str, ...]
    pairs: tuple[tuple[str, str], ...]
    query_protein_count: int
    target_protein_count: int
    max_target_seqs: int
    worker_slot: int

    def to_dict(self) -> dict[str, object]:
        return {
            "target": self.target,
            "queries": list(self.queries),
            "pairs": [list(p) for p in self.pairs],
            "query_protein_count": self.query_protein_count,
            "target_protein_count": self.target_protein_count,
            "max_target_seqs": self.max_target_seqs,
            "worker_slot": self.worker_slot,
        }


def plan_target_batches(
    pairs: Iterable[tuple[str, str]],
    protein_counts: Mapping[str, int],
    *,
    config: DiamondConfig | None = None,
) -> tuple[tuple[TargetBatch, ...], int, int]:
    """Group pairs into target batches and schedule them via LPT bin-packing.

    Parameters
    ----------
    pairs:
        Canonical or unordered genome pairs ``[(A, B), ...]``.
    protein_counts:
        Mapping ``{genome_label: n_proteins}`` used to estimate batch work.
    config:
        Optional :class:`DiamondConfig` (controls ``orientation``, ``workers``,
        ``threads``, and per-batch ``-k`` resolution).

    Returns
    -------
    tuple
        ``(batches_in_lpt_order, workers, threads_per_worker)`` where batches
        are sorted descending by ``query_protein_count`` (Longest Processing
        Time first) and each batch carries its assigned ``worker_slot``.
    """
    cfg = config or DiamondConfig()
    canon_pairs = sorted({canonical_pair(a, b) for a, b in pairs})
    if not canon_pairs:
        workers, per_t = cfg.resolve_worker_layout(0)
        return (), workers, per_t

    for a, b in canon_pairs:
        if a not in protein_counts or b not in protein_counts:
            missing = sorted({a, b} - set(protein_counts))
            raise ValueError(f"missing protein count for genome(s): {missing}")

    by_target: dict[str, list[str]] = defaultdict(list)
    if cfg.orientation in ("target", "upper_tri"):
        for a, b in canon_pairs:
            # a <= b: query = a, target = b
            by_target[b].append(a)
    else:
        # Balanced greedy orientation weighted by query protein count so no
        # single hub dominates target work on dense or sparse graphs.
        target_load: dict[str, int] = defaultdict(int)
        # Assign self-pairs first (fixed target)
        cross_pairs: list[tuple[str, str]] = []
        for a, b in canon_pairs:
            if a == b:
                by_target[a].append(a)
                target_load[a] += int(protein_counts[a])
            else:
                cross_pairs.append((a, b))
        # Process heavier cross-pairs first for tighter load balance
        cross_pairs.sort(
            key=lambda p: (
                -(int(protein_counts[p[0]]) + int(protein_counts[p[1]])),
                p[0],
                p[1],
            )
        )
        for a, b in cross_pairs:
            load_if_b = target_load[b] + int(protein_counts[a])
            load_if_a = target_load[a] + int(protein_counts[b])
            if (load_if_b, target_load[b], b) <= (load_if_a, target_load[a], a):
                by_target[b].append(a)
                target_load[b] = load_if_b
            else:
                by_target[a].append(b)
                target_load[a] = load_if_a

    # Build raw batch descriptors and sort in LPT descending order
    raw_batches: list[tuple[int, int, int, str, tuple[str, ...]]] = []
    for target, q_list in by_target.items():
        sorted_qs = tuple(sorted(set(q_list)))
        q_prots = sum(int(protein_counts[q]) for q in sorted_qs)
        t_prots = int(protein_counts[target])
        raw_batches.append((q_prots, len(sorted_qs), t_prots, target, sorted_qs))

    raw_batches.sort(key=lambda item: (-item[0], -item[1], -item[2], item[3]))
    workers, threads_per_worker = cfg.resolve_worker_layout(len(raw_batches))

    # LPT bin-packing across workers (assign each heavy batch to lightest bin)
    bin_loads = [0] * workers
    scheduled: list[TargetBatch] = []
    for q_prots, _nq, t_prots, target, sorted_qs in raw_batches:
        slot = min(range(workers), key=lambda idx: (bin_loads[idx], idx))
        bin_loads[slot] += q_prots
        batch_pairs = tuple(sorted(canonical_pair(q, target) for q in sorted_qs))
        k_val = cfg.resolve_max_target_seqs(target=target, queries=sorted_qs)
        scheduled.append(
            TargetBatch(
                target=target,
                queries=sorted_qs,
                pairs=batch_pairs,
                query_protein_count=q_prots,
                target_protein_count=t_prots,
                max_target_seqs=k_val,
                worker_slot=slot,
            )
        )
    return tuple(scheduled), workers, threads_per_worker


def _make_prefix_tags(genomes: Iterable[str]) -> tuple[dict[str, str], dict[str, str]]:
    """Create collision-free FASTA sequence prefix tags that never contain ``|``."""
    sorted_genomes = sorted({str(g) for g in genomes})
    genome_to_tag: dict[str, str] = {}
    tag_to_genome: dict[str, str] = {}
    need_safe_tags = any(
        ("|" in g) or any(ch.isspace() for ch in g) for g in sorted_genomes
    )
    if not need_safe_tags:
        for g in sorted_genomes:
            genome_to_tag[g] = g
            tag_to_genome[g] = g
        return genome_to_tag, tag_to_genome

    for idx, g in enumerate(sorted_genomes):
        tag = f"g{idx}"
        genome_to_tag[g] = tag
        tag_to_genome[tag] = g
    return genome_to_tag, tag_to_genome


def _write_prefixed_fasta(
    src_fasta: Path,
    dst_fasta: Path,
    prefix_tag: str,
) -> int:
    """Write a ``>{prefix_tag}|{seqid}`` copy of ``src_fasta``, returning record count."""
    dst_fasta.parent.mkdir(parents=True, exist_ok=True)
    n_records = 0
    with _open_text(src_fasta) as fin, dst_fasta.open(
        "w", encoding="utf-8", buffering=256 * 1024
    ) as fout:
        for line in fin:
            if line.startswith(">"):
                header = line[1:].strip()
                if not header:
                    continue
                seqid = header.split()[0]
                fout.write(f">{prefix_tag}|{seqid}\n")
                n_records += 1
            else:
                fout.write(line)
    return n_records


def build_diamond_dbs(
    fastas: Mapping[str, str | Path],
    db_dir: str | Path,
    *,
    threads: int | None = None,
    overwrite: bool = False,
    diamond_bin: str = "diamond",
    log_dir: str | Path | None = None,
) -> dict[str, Path]:
    """Build per-genome DIAMOND ``.dmnd`` databases with resumable skipping.

    Parameters
    ----------
    fastas:
        Mapping ``{genome_label: fasta_path}`` (prefixed or unprefixed).
    db_dir:
        Output directory where ``{safe_name}.dmnd`` files are written.
    threads:
        Thread count passed to ``diamond makedb`` (resolved via
        :func:`pancake.runtime.resolve_threads`).
    overwrite:
        When ``False`` (default), skips any existing non-empty ``.dmnd`` file.
    """
    out_dir = Path(db_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    eff_threads = resolve_threads(threads)
    logs = Path(log_dir) if log_dir is not None else None
    if logs is not None:
        logs.mkdir(parents=True, exist_ok=True)

    genome_to_tag, _ = _make_prefix_tags(fastas.keys())
    dbs: dict[str, Path] = {}
    for genome in sorted(fastas):
        src = Path(fastas[genome])
        if not src.is_file():
            raise FileNotFoundError(f"cannot build DIAMOND DB; FASTA missing: {src}")
        tag = genome_to_tag[genome]
        dmnd_path = out_dir / f"{tag}.dmnd"
        if not overwrite and dmnd_path.is_file() and dmnd_path.stat().st_size > 0:
            dbs[genome] = dmnd_path
            continue

        tmp_prefix = out_dir / f".{tag}.{os.getpid()}.tmp"
        tmp_dmnd = out_dir / f".{tag}.{os.getpid()}.tmp.dmnd"
        cmd = [
            diamond_bin,
            "makedb",
            "--in",
            str(src),
            "-d",
            str(tmp_prefix),
            "--threads",
            str(eff_threads),
        ]
        try:
            proc = subprocess.run(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            if logs is not None:
                (logs / f"makedb_{tag}.log").write_text(
                    (proc.stdout or "") + (proc.stderr or ""),
                    encoding="utf-8",
                )
            if proc.returncode != 0:
                detail = (proc.stderr or proc.stdout or "").strip()[-400:]
                raise RuntimeError(
                    f"diamond makedb failed for {genome!r} (rc={proc.returncode}): {detail}"
                )
            if not tmp_dmnd.is_file():
                raise RuntimeError(
                    f"diamond makedb did not produce expected file {tmp_dmnd}"
                )
            os.replace(tmp_dmnd, dmnd_path)
        except Exception:
            tmp_dmnd.unlink(missing_ok=True)
            raise
        dbs[genome] = dmnd_path
    return dbs


def demux_four_col_stream(
    lines: Iterable[str],
    out_dir: str | Path,
    *,
    target: str,
    queries: Iterable[str],
    minimal_outfmt: bool = True,
    tag_to_genome: Mapping[str, str] | None = None,
    verify_before_commit: Callable[[], None] | None = None,
) -> dict[tuple[str, str], int]:
    """Stream-demultiplex prefixed DIAMOND stdout directly into atomic ``{A}__{B}.tsv`` files.

    Each input line is expected to carry ``{q_tag}|{q_gene}\\t{s_tag}|{s_gene}\\t...``.
    When ``minimal_outfmt=True`` (the 4-column score-only fast path), the 8 unused
    BLAST columns (``pident..send``) are padded with zeros so frozen
    :func:`pancake.coll.io.blast_from_tsv` parses the resulting 12-column TSV
    losslessly.

    All outputs are written to temporary files first and atomically renamed via
    :func:`os.replace` only after the stream completes and optional
    ``verify_before_commit`` succeeds.
    """
    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)
    target_str = str(target)
    query_list = sorted({str(q) for q in queries})
    if not query_list:
        if verify_before_commit is not None:
            verify_before_commit()
        return {}

    pid = os.getpid()
    tid = threading.get_ident()
    tmp_paths: dict[str, Path] = {}
    final_paths: dict[str, Path] = {}
    pair_of_query: dict[str, tuple[str, str]] = {}
    flipped_query: dict[str, bool] = {}
    handles: dict[str, object] = {}
    counts: dict[tuple[str, str], int] = {}

    committed = False
    try:
        for q_sp in query_list:
            pair = canonical_pair(q_sp, target_str)
            pair_of_query[q_sp] = pair
            # Canonical file is {pair[0]}__{pair[1]}.tsv: ensure col1 ∈ pair[0], col2 ∈ pair[1]
            flipped_query[q_sp] = q_sp != pair[0]
            counts[pair] = 0
            a, b = pair
            final_p = dest / f"{a}__{b}.tsv"
            tmp_p = dest / f".{a}__{b}.tsv.{pid}.{tid}.tmp"
            final_paths[q_sp] = final_p
            tmp_paths[q_sp] = tmp_p
            handles[q_sp] = tmp_p.open("w", encoding="utf-8", buffering=256 * 1024)

        tag_map = dict(tag_to_genome) if tag_to_genome is not None else None
        pad = _EIGHT_ZERO_PAD if minimal_outfmt else ""

        for raw_line in lines:
            if not raw_line or raw_line == "\n" or raw_line[0] == "#":
                continue
            tab1 = raw_line.find("\t")
            if tab1 < 0:
                raise ValueError(f"malformed DIAMOND output line (missing tabs): {raw_line!r}")
            tab2 = raw_line.find("\t", tab1 + 1)
            if tab2 < 0:
                raise ValueError(f"malformed DIAMOND output line (< 3 columns): {raw_line!r}")
            q_full = raw_line[:tab1]
            s_full = raw_line[tab1 + 1 : tab2]
            bar1 = q_full.find("|")
            bar2 = s_full.find("|")
            if bar1 < 0 or bar2 < 0:
                raise ValueError(
                    f"expected '{{tag}}|{{gene_id}}' prefix in DIAMOND line, got "
                    f"q={q_full!r}, s={s_full!r}"
                )
            q_tag = q_full[:bar1]
            q_sp = tag_map[q_tag] if (tag_map is not None and q_tag in tag_map) else q_tag
            if q_sp not in handles:
                raise ValueError(
                    f"unexpected query genome {q_sp!r} (tag={q_tag!r}) in target batch "
                    f"{target_str!r}; expected one of {query_list}"
                )
            q_id = q_full[bar1 + 1 :]
            s_id = s_full[bar2 + 1 :]
            tail = raw_line[tab2:]
            if not tail.endswith("\n"):
                tail = tail + "\n"
            if not flipped_query[q_sp]:
                handles[q_sp].write(f"{q_id}\t{s_id}{pad}{tail}")  # type: ignore[union-attr]
            elif minimal_outfmt:
                # Pair was oriented as (query=B, target=A) with A < B; emit col1=A, col2=B
                handles[q_sp].write(f"{s_id}\t{q_id}{pad}{tail}")  # type: ignore[union-attr]
            else:
                # Full 12-col flipped row: swap qseqid/sseqid and qstart,qend <-> sstart,send
                rest = tail[1:].rstrip("\n\r").split("\t")
                if len(rest) >= 10:
                    rest[4], rest[5], rest[6], rest[7] = (
                        rest[6],
                        rest[7],
                        rest[4],
                        rest[5],
                    )
                handles[q_sp].write(f"{s_id}\t{q_id}\t" + "\t".join(rest) + "\n")  # type: ignore[union-attr]
            counts[pair_of_query[q_sp]] += 1

        for fh in handles.values():
            fh.close()  # type: ignore[union-attr]
        handles.clear()

        if verify_before_commit is not None:
            verify_before_commit()

        for q_sp in query_list:
            os.replace(tmp_paths[q_sp], final_paths[q_sp])
        committed = True
        return counts
    finally:
        for fh in handles.values():
            try:
                fh.close()  # type: ignore[union-attr]
            except Exception:
                pass
        if not committed:
            for tmp_p in tmp_paths.values():
                tmp_p.unlink(missing_ok=True)


def build_diamond_blastp_cmd(
    *,
    db_path: Path,
    query_fasta: Path,
    batch: TargetBatch,
    threads_per_worker: int,
    tmpdir: Path,
    config: DiamondConfig,
) -> list[str]:
    """Construct the exact ``diamond blastp`` argv for one Arch-A target batch."""
    outfmt_cols = FOUR_COL_OUTFMT if config.minimal_outfmt else TWELVE_COL_OUTFMT
    cmd = [
        config.diamond_bin,
        "blastp",
        "-d",
        str(db_path),
        "-q",
        str(query_fasta),
        "-f",
        "6",
        *outfmt_cols,
        *DIAMOND_PRESETS[config.preset],
        "-k",
        str(batch.max_target_seqs),
        "-e",
        str(config.evalue),
        "--index-chunks",
        str(config.index_chunks),
        "--comp-based-stats",
        str(config.comp_based_stats),
    ]
    if config.no_self_hits:
        cmd.append("--no-self-hits")
    cmd.extend(
        [
            "--threads",
            str(threads_per_worker),
            "--tmpdir",
            str(tmpdir),
            *config.extra_args,
        ]
    )
    return cmd


def get_diamond_version(diamond_bin: str = "diamond") -> str:
    """Probe and cache the DIAMOND executable version string."""
    resolved = shutil.which(diamond_bin) or diamond_bin
    try:
        mtime_ns = Path(resolved).stat().st_mtime_ns
    except OSError:
        mtime_ns = None
    key = (str(resolved), mtime_ns)
    if key in _DIAMOND_VERSION_CACHE:
        return _DIAMOND_VERSION_CACHE[key]
    version_str = "unknown"
    try:
        proc = subprocess.run(
            [diamond_bin, "version"],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0:
            raw = (proc.stdout or proc.stderr or "").strip()
            if raw:
                version_str = raw.splitlines()[0].strip()
    except OSError:
        version_str = "unknown"
    _DIAMOND_VERSION_CACHE[key] = version_str
    return version_str


def _pair_cache_params(
    cfg: DiamondConfig,
    pair: tuple[str, str],
) -> dict[str, object]:
    """Canonical parameter fingerprint for one canonical genome pair."""
    a, b = pair
    return {
        "preset": cfg.preset,
        "evalue": float(cfg.evalue),
        "max_target_seqs": cfg.resolve_max_target_seqs(target=b, queries=(a,)),
        "has_wgd": bool(cfg.has_wgd),
        "wgd_genomes": list(cfg.wgd_genomes),
        "orientation": cfg.orientation,
        "minimal_outfmt": bool(cfg.minimal_outfmt),
        "no_self_hits": bool(cfg.no_self_hits),
        "index_chunks": int(cfg.index_chunks),
        "comp_based_stats": int(cfg.comp_based_stats),
        "extra_args": list(cfg.extra_args),
    }


def _load_cache_manifest(dest: Path) -> dict[str, dict[str, object]]:
    """Read existing DIAMOND pair cache manifest, returning ``{}`` if absent or invalid."""
    mpath = dest / CACHE_MANIFEST_FILENAME
    if not mpath.is_file():
        return {}
    try:
        payload = json.loads(mpath.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if not isinstance(payload, dict):
        return {}
    if payload.get("schema_version") != _CACHE_MANIFEST_SCHEMA_VERSION:
        return {}
    pairs_map = payload.get("pairs")
    return dict(pairs_map) if isinstance(pairs_map, dict) else {}


def _write_cache_manifest(dest: Path, pairs_map: Mapping[str, dict[str, object]]) -> Path:
    """Atomically write ``.diamond_cache_manifest.json`` into ``dest``."""
    mpath = dest / CACHE_MANIFEST_FILENAME
    tmp_path = dest / f".{CACHE_MANIFEST_FILENAME}.{os.getpid()}.{threading.get_ident()}.tmp"
    payload = {
        "schema_version": _CACHE_MANIFEST_SCHEMA_VERSION,
        "pairs": {k: pairs_map[k] for k in sorted(pairs_map)},
    }
    try:
        tmp_path.write_text(
            json.dumps(payload, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        os.replace(tmp_path, mpath)
    finally:
        tmp_path.unlink(missing_ok=True)
    return mpath


def _check_cached_pair(
    out_tsv: Path,
    entry: object,
    *,
    pair: tuple[str, str],
    fasta_hashes: Mapping[str, str],
    diamond_version: str,
    expected_params: Mapping[str, object],
) -> tuple[bool, str | None]:
    """Verify whether an existing pair TSV matches manifest hashes and parameters."""
    if not isinstance(entry, dict):
        return False, "missing_cache_manifest"
    if entry.get("pair") != list(pair):
        return False, "pair_mismatch"
    if entry.get("diamond_version") != diamond_version:
        return False, "diamond_version_changed"
    a, b = pair
    expected_hashes = {a: fasta_hashes[a], b: fasta_hashes[b]}
    if entry.get("input_fasta_sha256") != expected_hashes:
        return False, "input_fasta_changed"
    if entry.get("params") != dict(expected_params):
        return False, "params_changed"
    expected_sha = entry.get("output_sha256")
    expected_bytes = entry.get("output_bytes")
    if not isinstance(expected_sha, str) or not isinstance(expected_bytes, int):
        return False, "incomplete_cache_manifest"
    try:
        actual_bytes = out_tsv.stat().st_size
    except OSError:
        return False, "output_unreadable"
    if actual_bytes != expected_bytes or sha256_file(out_tsv) != expected_sha:
        return False, "output_sha256_mismatch"
    return True, None


@dataclass(frozen=True)
class DiamondRunResult:
    """Auditable summary of an Arch-A DIAMOND execution."""

    out_dir: Path
    preset: str
    minimal_outfmt: bool
    workers: int
    threads_per_worker: int
    tmpdir: Path
    requested_pairs: tuple[tuple[str, str], ...]
    skipped_pairs: tuple[tuple[str, str], ...]
    executed_pairs: tuple[tuple[str, str], ...]
    batches: tuple[TargetBatch, ...]
    pair_hit_counts: dict[tuple[str, str], int]
    output_files: dict[tuple[str, str], Path]
    timings: dict[str, float] = field(default_factory=dict)
    evalue: float = 1e-5
    max_target_seqs: int | None = None
    diamond_version: str = "unknown"
    input_fasta_sha256: dict[str, str] = field(default_factory=dict)
    cache_invalidated_pairs: dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> dict[str, object]:
        return {
            "out_dir": str(self.out_dir),
            "preset": self.preset,
            "evalue": self.evalue,
            "max_target_seqs": self.max_target_seqs,
            "diamond_version": self.diamond_version,
            "minimal_outfmt": self.minimal_outfmt,
            "workers": self.workers,
            "threads_per_worker": self.threads_per_worker,
            "tmpdir": str(self.tmpdir),
            "n_requested_pairs": len(self.requested_pairs),
            "n_skipped_pairs": len(self.skipped_pairs),
            "n_executed_pairs": len(self.executed_pairs),
            "n_target_batches": len(self.batches),
            "input_fasta_sha256": dict(sorted(self.input_fasta_sha256.items())),
            "cache_invalidated_pairs": dict(sorted(self.cache_invalidated_pairs.items())),
            "requested_pairs": [list(p) for p in self.requested_pairs],
            "skipped_pairs": [list(p) for p in self.skipped_pairs],
            "executed_pairs": [list(p) for p in self.executed_pairs],
            "batches": [b.to_dict() for b in self.batches],
            "pair_hit_counts": {
                f"{a}__{b}": c for (a, b), c in sorted(self.pair_hit_counts.items())
            },
            "timings": dict(self.timings),
        }


def run_diamond_pairs(
    proteins: Mapping[str, str | Path],
    pairs: Iterable[tuple[str, str]],
    out_dir: str | Path,
    *,
    config: DiamondConfig | None = None,
    log_dir: str | Path | None = None,
) -> DiamondRunResult:
    """Run Arch-A balanced target-batched 4-col DIAMOND on an explicit pair list.

    Parameters
    ----------
    proteins:
        Mapping ``{genome_label: protein_fasta_path}`` (plain or ``.gz``).
    pairs:
        Explicit list of genome pairs ``[(A, B), ...]`` (canonicalized to
        ``A <= B``; accepts output directly from :func:`pancake.multigenome.pairing.plan_pairs`).
    out_dir:
        Output directory where atomic ``{A}__{B}.tsv`` files are written.
    config:
        Optional :class:`DiamondConfig` (defaults to ``fast`` preset, 4-col
        score-only streaming demux, resumable skipping).
    log_dir:
        Optional directory for per-target DIAMOND stderr logs.
    """
    cfg = config or DiamondConfig()
    dest = Path(out_dir)
    dest.mkdir(parents=True, exist_ok=True)
    base_tmp = resolve_tmpdir(cfg.tmpdir)

    protein_paths = {str(k): Path(v) for k, v in proteins.items()}
    requested = tuple(sorted({canonical_pair(a, b) for a, b in pairs}))
    for a, b in requested:
        if a not in protein_paths or b not in protein_paths:
            missing = sorted({a, b} - set(protein_paths))
            raise ValueError(f"pair ({a!r}, {b!r}) references unknown genome(s): {missing}")

    t_all0 = time.perf_counter()
    requested_genomes = sorted({g for pair in requested for g in pair})
    input_fasta_sha256: dict[str, str] = {}
    for genome in requested_genomes:
        src = protein_paths[genome]
        if not src.is_file():
            raise FileNotFoundError(f"protein FASTA not found for {genome!r}: {src}")
        input_fasta_sha256[genome] = sha256_file(src)

    diamond_version = get_diamond_version(cfg.diamond_bin)
    cache_pairs = _load_cache_manifest(dest)
    pair_expected_params = {pair: _pair_cache_params(cfg, pair) for pair in requested}

    skipped: list[tuple[str, str]] = []
    pending: list[tuple[str, str]] = []
    cache_invalidated: dict[str, str] = {}
    output_files: dict[tuple[str, str], Path] = {}
    for pair in requested:
        a, b = pair
        pair_key = f"{a}__{b}"
        out_tsv = dest / f"{pair_key}.tsv"
        output_files[pair] = out_tsv
        if not cfg.overwrite and out_tsv.is_file():
            ok, reason = _check_cached_pair(
                out_tsv,
                cache_pairs.get(pair_key),
                pair=pair,
                fasta_hashes=input_fasta_sha256,
                diamond_version=diamond_version,
                expected_params=pair_expected_params[pair],
            )
            if ok:
                skipped.append(pair)
                continue
            assert reason is not None
            cache_invalidated[pair_key] = reason
            logger.info("DIAMOND cache invalidated for %s (%s); re-running", pair_key, reason)
        elif cfg.overwrite and out_tsv.is_file():
            cache_invalidated[pair_key] = "overwrite"
        pending.append(pair)

    if not pending:
        workers, per_t = cfg.resolve_worker_layout(0)
        return DiamondRunResult(
            out_dir=dest,
            preset=cfg.preset,
            minimal_outfmt=cfg.minimal_outfmt,
            workers=workers,
            threads_per_worker=per_t,
            tmpdir=base_tmp,
            requested_pairs=requested,
            skipped_pairs=tuple(skipped),
            executed_pairs=(),
            batches=(),
            pair_hit_counts={},
            output_files=output_files,
            timings={
                "prep_sec": 0.0,
                "makedb_sec": 0.0,
                "blast_demux_sec": 0.0,
                "total_sec": round(time.perf_counter() - t_all0, 4),
            },
            evalue=cfg.evalue,
            max_target_seqs=cfg.max_target_seqs,
            diamond_version=diamond_version,
            input_fasta_sha256=input_fasta_sha256,
            cache_invalidated_pairs=cache_invalidated,
        )

    active_genomes = sorted({g for pair in pending for g in pair})
    genome_to_tag, tag_to_genome = _make_prefix_tags(active_genomes)
    logs = Path(log_dir) if log_dir is not None else None
    if logs is not None:
        logs.mkdir(parents=True, exist_ok=True)

    run_tmp = Path(tempfile.mkdtemp(prefix="pancake_diamond_", dir=str(base_tmp)))
    pref_dir = run_tmp / "prefixed"
    db_dir = run_tmp / "db"
    pref_dir.mkdir(parents=True, exist_ok=True)
    db_dir.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Prefix active FASTAs once and record exact protein counts for LPT
        t0 = time.perf_counter()
        pref_fastas: dict[str, Path] = {}
        protein_counts: dict[str, int] = {}
        for genome in active_genomes:
            src = protein_paths[genome]
            if not src.is_file():
                raise FileNotFoundError(f"protein FASTA not found for {genome!r}: {src}")
            tag = genome_to_tag[genome]
            dst = pref_dir / f"{tag}.faa"
            protein_counts[genome] = _write_prefixed_fasta(src, dst, tag)
            pref_fastas[genome] = dst
        prep_sec = time.perf_counter() - t0

        # 2. Group into target batches and LPT-schedule across workers
        batches, workers, threads_per_worker = plan_target_batches(
            pending, protein_counts, config=cfg
        )

        # 3. Build .dmnd DBs only for active targets
        t0 = time.perf_counter()
        target_fastas = {b.target: pref_fastas[b.target] for b in batches}
        target_dbs = build_diamond_dbs(
            target_fastas,
            db_dir,
            threads=resolve_threads(cfg.threads),
            overwrite=True,
            diamond_bin=cfg.diamond_bin,
            log_dir=logs,
        )
        makedb_sec = time.perf_counter() - t0

        # 4. Execute target batches in LPT order with streaming atomic demux
        t0 = time.perf_counter()

        def _execute_batch(batch: TargetBatch) -> dict[tuple[str, str], int]:
            t_tag = genome_to_tag[batch.target]
            q_cat = run_tmp / f"qbatch_{t_tag}.faa"
            batch_tmp = run_tmp / f"dtmp_{t_tag}"
            batch_tmp.mkdir(parents=True, exist_ok=True)
            try:
                with q_cat.open("wb") as wfh:
                    for q_sp in batch.queries:
                        with pref_fastas[q_sp].open("rb") as rfh:
                            shutil.copyfileobj(rfh, wfh, length=1024 * 1024)

                cmd = build_diamond_blastp_cmd(
                    db_path=target_dbs[batch.target],
                    query_fasta=q_cat,
                    batch=batch,
                    threads_per_worker=threads_per_worker,
                    tmpdir=batch_tmp,
                    config=cfg,
                )
                stderr_path = (
                    (logs / f"target_{t_tag}.log")
                    if logs is not None
                    else (run_tmp / f"target_{t_tag}.stderr.log")
                )
                with stderr_path.open("w", encoding="utf-8") as errfh:
                    proc = subprocess.Popen(
                        cmd,
                        stdout=subprocess.PIPE,
                        stderr=errfh,
                        text=True,
                        bufsize=1024 * 1024,
                    )
                    assert proc.stdout is not None

                    def _verify_rc() -> None:
                        rc = proc.wait()
                        if rc != 0:
                            errfh.flush()
                            detail = ""
                            try:
                                detail = stderr_path.read_text(
                                    encoding="utf-8", errors="replace"
                                ).strip()[-400:]
                            except OSError:
                                pass
                            raise RuntimeError(
                                f"diamond blastp failed for target {batch.target!r} "
                                f"(rc={rc}): {detail}"
                            )

                    try:
                        return demux_four_col_stream(
                            proc.stdout,
                            dest,
                            target=batch.target,
                            queries=batch.queries,
                            minimal_outfmt=cfg.minimal_outfmt,
                            tag_to_genome=tag_to_genome,
                            verify_before_commit=_verify_rc,
                        )
                    finally:
                        if proc.poll() is None:
                            proc.kill()
                            proc.wait()
            finally:
                q_cat.unlink(missing_ok=True)
                shutil.rmtree(batch_tmp, ignore_errors=True)

        pair_hit_counts: dict[tuple[str, str], int] = {}
        if workers == 1 or len(batches) == 1:
            for batch in batches:
                pair_hit_counts.update(_execute_batch(batch))
        else:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                futures = [pool.submit(_execute_batch, batch) for batch in batches]
                for fut in as_completed(futures):
                    pair_hit_counts.update(fut.result())

        blast_demux_sec = time.perf_counter() - t0
    finally:
        if not cfg.keep_temp:
            shutil.rmtree(run_tmp, ignore_errors=True)

    for pair in sorted(pending):
        a, b = pair
        pair_key = f"{a}__{b}"
        out_tsv = output_files[pair]
        if out_tsv.is_file():
            cache_pairs[pair_key] = {
                "pair": [a, b],
                "diamond_version": diamond_version,
                "input_fasta_sha256": {a: input_fasta_sha256[a], b: input_fasta_sha256[b]},
                "params": dict(pair_expected_params[pair]),
                "output_file": out_tsv.name,
                "output_sha256": sha256_file(out_tsv),
                "output_bytes": out_tsv.stat().st_size,
                "hit_count": int(pair_hit_counts.get(pair, 0)),
            }
    _write_cache_manifest(dest, cache_pairs)

    return DiamondRunResult(
        out_dir=dest,
        preset=cfg.preset,
        minimal_outfmt=cfg.minimal_outfmt,
        workers=workers,
        threads_per_worker=threads_per_worker,
        tmpdir=base_tmp,
        requested_pairs=requested,
        skipped_pairs=tuple(skipped),
        executed_pairs=tuple(sorted(pending)),
        batches=batches,
        pair_hit_counts=dict(sorted(pair_hit_counts.items())),
        output_files=output_files,
        timings={
            "prep_sec": round(prep_sec, 4),
            "makedb_sec": round(makedb_sec, 4),
            "blast_demux_sec": round(blast_demux_sec, 4),
            "total_sec": round(time.perf_counter() - t_all0, 4),
        },
        evalue=cfg.evalue,
        max_target_seqs=cfg.max_target_seqs,
        diamond_version=diamond_version,
        input_fasta_sha256=input_fasta_sha256,
        cache_invalidated_pairs=cache_invalidated,
    )


__all__ = [
    "CACHE_MANIFEST_FILENAME",
    "DIAMOND_PRESETS",
    "DiamondConfig",
    "DiamondRunResult",
    "FOUR_COL_OUTFMT",
    "TWELVE_COL_OUTFMT",
    "TargetBatch",
    "build_diamond_blastp_cmd",
    "build_diamond_dbs",
    "count_fasta_sequences",
    "demux_four_col_stream",
    "get_diamond_version",
    "plan_target_batches",
    "resolve_tmpdir",
    "run_diamond_pairs",
    "validate_diamond_flags",
]
