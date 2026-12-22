#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Block-level filtering of a .coll file (Thor's counterpart of WGDI ``-c``).

WGDI's correspondence step ("extract event-related genomic alignment")
selects the collinear blocks belonging to the evolutionary event under
study — by block p-value, length, dot-colour homology score, tandem
content and Ks window. Where WGDI writes yet another CSV dialect, this
filter writes a real ``.coll`` file (plus a renumbered ``.blockinfo``
when the input statistics are in the native format), so every downstream
consumer — ``ghm``, ``multiplicon``, ``karyotype``, ``consistency`` —
works on the filtered result unchanged.

The computation/selection split is the point: the engines run once,
thresholds are tuned on the persisted statistics. All predicates are
optional; with every default the output is the input minus blocks
shorter than ``min_length`` (the WGDI ``-c`` default, 5).
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

from pancake.coll.blockinfo import (
    BLOCKINFO_COLUMNS,
    block_ks_medians,
    is_native_info,
    read_info,
    read_ks_table,
)

logger = logging.getLogger(__name__)

_HEADER_STATS_RE = re.compile(
    r"^# Alignment (\d+): score=\S+ pvalue=(\S+) N=(\d+) (\S+)&(\S+) (\S+)\s*$"
)
_RENUMBER_RE = re.compile(r"^# Alignment \d+:")


class CollBlock:
    """One parsed .coll block: the raw header line, its statistics and
    the verbatim anchor rows (re-emitted byte-identical)."""

    def __init__(self, header: str):
        match = _HEADER_STATS_RE.match(header)
        if match is None:
            raise ValueError(f"malformed .coll header: {header!r}")
        self.header = header
        self.number = int(match.group(1))
        self.pvalue = float(match.group(2))
        self.n = int(match.group(3))
        self.chr1, self.chr2 = match.group(4), match.group(5)
        self.direct = match.group(6)
        self.rows: list[str] = []

    @property
    def anchor_pairs(self) -> list[tuple[str, str]]:
        return [
            (fields[0], fields[2])
            for fields in (row.split("\t") for row in self.rows)
            if len(fields) >= 4
        ]


def parse_coll(coll_path: str | Path) -> list[CollBlock]:
    """Parse a .coll file into blocks, keeping every line verbatim."""
    blocks: list[CollBlock] = []
    current: CollBlock | None = None
    with open(coll_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n\r")
            if not line:
                continue
            if line.startswith("#"):
                if line.startswith("# Alignment"):
                    current = CollBlock(line)
                    blocks.append(current)
                continue
            if current is not None:
                current.rows.append(line)
    return blocks


def _write_coll(blocks: list[CollBlock], out_path: Path) -> None:
    with open(out_path, "w", encoding="utf-8") as handle:
        for number, block in enumerate(blocks, start=1):
            handle.write(
                _RENUMBER_RE.sub(f"# Alignment {number}:", block.header) + "\n"
            )
            for row in block.rows:
                handle.write(row + "\n")


def _write_filtered_blockinfo(
    info_path: str | Path, kept: dict[int, int], out_path: Path
) -> None:
    """Rewrite a native .blockinfo keeping ``kept`` (old -> new alignment
    numbers); lines pass through verbatim apart from the renumbering."""
    with open(info_path, encoding="utf-8") as handle:
        lines = [line.rstrip("\n\r") for line in handle]
    out_lines: list[str] = []
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue  # the comment preamble of files written earlier
        fields = line.split("\t")
        if fields[0] == "alignment":
            continue  # the column header is written afresh
        number = int(fields[0])
        if number in kept:
            fields[0] = str(kept[number])
            out_lines.append("\t".join(fields))
    with open(out_path, "w", encoding="utf-8") as handle:
        handle.write("\t".join(BLOCKINFO_COLUMNS) + "\n")
        for line in out_lines:
            handle.write(line + "\n")


def run_collfilter(
    coll_path: str | Path,
    out_prefix: str | Path,
    *,
    info_path: str | Path | None = None,
    ks_path: str | Path | None = None,
    ks_col: str = "ks_NG86",
    pvalue: float = 1.0,
    min_length: int = 5,
    multiple: int = 1,
    homo: tuple[float, float] | None = None,
    ks_range: tuple[float, float] | None = None,
    drop_tandem: bool = False,
    tandem_ratio_max: float = 0.5,
) -> dict:
    """Filter the blocks of ``coll_path``; write ``<out_prefix>.coll``.

    Predicate semantics (a block that fails several predicates is counted
    against the first failed one only): ``pvalue`` and ``min_length`` read
    the .coll header;
    ``homo`` (a LO,HI range over the ``homo<multiple>`` column) and
    ``drop_tandem`` (tandem_ratio above ``tandem_ratio_max``) need
    ``info_path``; ``ks_range`` (a LO,HI window over the block's median
    anchor Ks) reads ``ks_path`` when given, else the ``ks_median``
    column of a WGDI-format ``info_path``. Blocks without a value for an
    active predicate are dropped (an unevaluable filter is a failed
    filter), except a nan tandem_ratio under ``drop_tandem``, which
    keeps the block — cross-genome runs carry no tandem evidence at all.

    An ``info_path`` must describe the same engine run as the .coll: the
    block-number sets have to coincide (native .blockinfo keys by the
    ``alignment`` column, a WGDI -bi CSV by row position), otherwise the
    statistics would silently misalign — a mismatch raises ``ValueError``.
    """
    if homo is not None or drop_tandem:
        if info_path is None:
            raise ValueError("--homo/--drop-tandem require --info")
    if homo is not None and not 1 <= multiple <= 5:
        raise ValueError("--multiple selects the homo1..homo5 column: 1-5")
    if ks_range is not None and ks_range[0] > ks_range[1]:
        raise ValueError("--ks-range expects LO,HI")

    blocks = parse_coll(coll_path)
    info = read_info(info_path) if info_path is not None else None
    info_by_alignment = (
        {int(row.alignment): row for row in info.itertuples(index=False)}
        if info is not None
        else {}
    )
    if info is not None and blocks:
        block_numbers = {block.number for block in blocks}
        info_numbers = set(info_by_alignment)
        if block_numbers != info_numbers:
            missing = sorted(block_numbers - info_numbers)
            extra = sorted(info_numbers - block_numbers)
            raise ValueError(
                f"{info_path} does not describe {coll_path}: block(s) without an "
                f"info row: {missing[:8]}{'...' if len(missing) > 8 else ''}; info "
                f"row(s) without a block: {extra[:8]}{'...' if len(extra) > 8 else ''}"
                " — the statistics must come from the same engine run as the .coll "
                "(collfilter renumbers both outputs; pair a filtered .coll with "
                "its own .blockinfo)"
            )

    ks_medians: dict[int, float] = {}
    if ks_range is not None:
        if ks_path is not None:
            ks_index = read_ks_table(ks_path, ks_col)
            ks_medians = block_ks_medians(
                {block.number: block.anchor_pairs for block in blocks}, ks_index
            )
        elif info is not None and "ks_median" in info.columns:
            ks_medians = {
                number: float(row.ks_median)
                for number, row in info_by_alignment.items()
                if row.ks_median == row.ks_median  # nan check
            }
        else:
            raise ValueError("--ks-range requires --ks or a WGDI -bi --info")

    dropped = {"pvalue": 0, "length": 0, "homo": 0, "ks": 0, "tandem": 0}
    kept_blocks: list[CollBlock] = []
    for block in blocks:
        row = info_by_alignment.get(block.number)
        reason = None
        if block.pvalue > pvalue:
            reason = "pvalue"
        elif block.n < min_length:
            reason = "length"
        elif homo is not None:
            value = getattr(row, f"homo{multiple}", None) if row else None
            if value is None or value != value or not homo[0] <= value <= homo[1]:
                reason = "homo"
        if reason is None and ks_range is not None:
            median = ks_medians.get(block.number)
            if median is None or not ks_range[0] <= median <= ks_range[1]:
                reason = "ks"
        if reason is None and drop_tandem:
            ratio = getattr(row, "tandem_ratio", None) if row else None
            if ratio is not None and ratio == ratio and ratio > tandem_ratio_max:
                reason = "tandem"
        if reason is None:
            kept_blocks.append(block)
        else:
            dropped[reason] += 1

    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    coll_out = Path(str(out_prefix) + ".coll")
    _write_coll(kept_blocks, coll_out)
    logger.info(
        "collfilter: kept %d/%d blocks of %s.", len(kept_blocks), len(blocks), coll_path
    )

    info_out = None
    if info_path is not None and is_native_info(info_path):
        renumber = {block.number: i for i, block in enumerate(kept_blocks, start=1)}
        info_out = Path(str(out_prefix) + ".blockinfo")
        _write_filtered_blockinfo(info_path, renumber, info_out)

    return {
        "total": len(blocks),
        "kept": len(kept_blocks),
        "dropped": dropped,
        "coll": coll_out,
        "blockinfo": info_out,
    }
